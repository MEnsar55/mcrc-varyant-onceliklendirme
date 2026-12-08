/* mcrc_tool arayüzü: saf (vanilla) JavaScript, dış kütüphane yok.
 * Bu dosya index.html'deki id ve class adlarına bağlıdır (bkz. README_TASARIM.md).
 * Veri her zaman textContent ile yazılır (innerHTML kullanılmaz), böylece metinler HTML sayılmaz.
 */
"use strict";

// ------------------------------------------------------------------ sabitler
const TABS = ["girdi", "durum", "sonuc", "muhur", "lab", "tasarim", "tur2"];
const POLL_MS = 1000;
const STATE_TR = { queued: "Sırada", running: "Çalışıyor", done: "Tamamlandı", error: "Hata" };
const LEVEL_TR = { info: "Bilgi", warn: "Uyarı", critical: "Kritik" };
const LEVEL_ORDER = { critical: 0, warn: 1, info: 2 };
const COLUMN_LABELS = {
  variant: "Varyant", position: "Konum", wt: "WT", mt: "Mutant", plddt: "pLDDT", rsa: "RSA",
  d_site: "d_site (Å)", flags: "Bayraklar", selected_arms: "Seçili kol",
  arm: "Kol", order: "Sıra no", rank_in_arm: "Kolda sıra", reason: "Gerekçe",
  mpnn_llr: "mpnn_llr (ek kanıt)", zs4_score: "zs4_score (ek kanıt)", zs4_rank: "zs4_rank (ek kanıt)",
  score: "Skor", bonus: "Konum bonusu",
};
const EVIDENCE_COLUMNS = ["mpnn_llr", "zs4_score", "zs4_rank"];
const SCORE_DESC_COLUMNS = ["zs4_score", "mpnn_llr"];   // büyük = iyi olan ek kanıt sütunları

// Arayüz durumu (tek yerde)
const state = {
  jobId: null,
  tab: "girdi",
  pollToken: 0,           // eski yoklamaları iptal etmek için
  job: null,              // son GET /api/jobs/<id> yanıtı
  loadedResultsFor: null, // sonuç tabloları hangi iş için yüklendi
  table: { sort: null, desc: false, offset: 0, limit: 50, q: "", maxRank: "", onlySelected: false },
  tableRequest: 0,
  caps: null,             // GET /api/capabilities yanıtı
};

// ------------------------------------------------------------------ küçük yardımcılar
const $ = (id) => document.getElementById(id);

/** Eleman üretir: el("td", {class: "sayi"}, "metin"). Çocuklar metin veya eleman olabilir. */
function el(tag, props, ...children) {
  const node = document.createElement(tag);
  for (const [key, value] of Object.entries(props || {})) {
    if (value === null || value === undefined || value === false) continue;
    if (key === "class") node.className = value;
    else node.setAttribute(key, value === true ? "" : value);
  }
  for (const child of children) {
    if (child === null || child === undefined) continue;
    node.append(child instanceof Node ? child : document.createTextNode(String(child)));
  }
  return node;
}

function clear(node) { node.replaceChildren(); }
function show(node, visible) { node.hidden = !visible; }

function showMessage(boxId, message) {
  const box = $(boxId);
  box.textContent = message || "";
  show(box, Boolean(message));
}

/** Tarayıcı depolaması kapalı olabilir; hata olursa sessizce geç. */
function rememberJob(id) {
  try { localStorage.setItem("mcrc_job", id || ""); } catch (e) { /* önemli değil */ }
}
function recalledJob() {
  try { return localStorage.getItem("mcrc_job") || ""; } catch (e) { return ""; }
}

/** API çağrısı. Hata durumunda sunucunun Türkçe mesajıyla Error fırlatır. */
async function api(method, url, body) {
  const options = { method, headers: {} };
  if (body instanceof FormData) {
    options.body = body;
  } else if (body !== undefined) {
    options.headers["Content-Type"] = "application/json";
    options.body = JSON.stringify(body);
  }
  let response;
  try {
    response = await fetch(url, options);
  } catch (err) {
    throw new Error("Sunucuya ulaşılamadı. run_ui.py çalışıyor mu?");
  }
  let data = null;
  try { data = await response.json(); } catch (err) { /* JSON olmayan yanıt */ }
  if (!response.ok) {
    const error = new Error((data && data.error) || `İstek başarısız (${response.status}).`);
    error.status = response.status;
    throw error;
  }
  return data;
}

function formatNumber(value, digits = 3) {
  if (value === null || value === undefined || value === "") return "—";
  if (typeof value !== "number") return String(value);
  return Number.isInteger(value) ? String(value) : String(Number(value.toFixed(digits)));
}

function formatDate(text) {
  if (!text) return "—";
  const date = new Date(text);
  return Number.isNaN(date.getTime()) ? text : date.toLocaleString("tr-TR");
}

function parseIntList(text, label) {
  const parts = text.split(/[,\s;]+/).filter(Boolean);
  return parts.map((part) => {
    if (!/^\d+$/.test(part)) throw new Error(`'${label}' alanında tamsayı olmayan değer var: ${part}`);
    return parseInt(part, 10);
  });
}

// ------------------------------------------------------------------ sekmeler
function showTab(name) {
  if (!TABS.includes(name)) name = "girdi";
  state.tab = name;
  for (const tab of TABS) {
    const button = $("sekme-" + tab);
    const selected = tab === name;
    button.setAttribute("aria-selected", selected ? "true" : "false");
    button.tabIndex = selected ? 0 : -1;
    show($("panel-" + tab), selected);
  }
  if (name === "sonuc") ensureResults();
  if (name === "muhur") renderSealPanel();
  if (name === "lab") { renderLabPanel(); if (state.job) loadComparison(); }
  if (name === "tasarim") ensureDesignDefaults();
  if (name === "tur2") { renderRound2Panel(); if (state.job) loadRound2(); }
}

function goToTab(name) {
  if (location.hash === "#" + name) showTab(name);
  else location.hash = name;   // hashchange olayı showTab'ı çağırır
}

function setupTabs() {
  for (const tab of TABS) {
    $("sekme-" + tab).addEventListener("click", () => goToTab(tab));
  }
  $("sekmeler").addEventListener("keydown", (event) => {   // ok tuşlarıyla gezinme
    const step = event.key === "ArrowRight" ? 1 : event.key === "ArrowLeft" ? -1 : 0;
    if (!step) return;
    const next = TABS[(TABS.indexOf(state.tab) + step + TABS.length) % TABS.length];
    goToTab(next);
    $("sekme-" + next).focus();
  });
  window.addEventListener("hashchange", () => showTab(location.hash.slice(1)));
}

// ------------------------------------------------------------------ iş listesi ve seçimi
async function loadJobList(selectId) {
  const select = $("is-secici");
  let data;
  try {
    data = await api("GET", "/api/jobs");
  } catch (err) {
    showMessage("genel-hata", err.message);
    return;
  }
  showMessage("genel-hata", "");
  clear(select);
  select.append(el("option", { value: "" }, data.jobs.length ? "(bir iş seçin)" : "(henüz iş yok)"));
  for (const job of data.jobs) {
    const parts = [job.name, STATE_TR[job.state] || job.state];
    if (job.sealed) parts.push("mühürlü");
    if (job.mock) parts.push("SAHTE VERİ");
    parts.push(formatDate(job.created_at));
    select.append(el("option", { value: job.job_id }, parts.join(" · ")));
  }
  select.value = selectId !== undefined ? selectId : state.jobId || "";
}

async function setJob(id) {
  state.jobId = id || null;
  state.job = null;
  state.loadedResultsFor = null;
  state.pollToken += 1;
  rememberJob(id);
  $("is-secici").value = id || "";
  if (!id) {
    renderJob(null);
    return;
  }
  await pollStatus(state.pollToken);
  if (state.tab === "sonuc") ensureResults();
}

/** Durumu yoklar; iş bitene kadar POLL_MS aralıkla tekrar eder. */
async function pollStatus(token) {
  if (token !== state.pollToken) return;   // başka işe geçilmiş
  let data;
  try {
    data = await api("GET", "/api/jobs/" + state.jobId);
  } catch (err) {
    showMessage("genel-hata", err.message);
    if (err.status === 404) return;
    setTimeout(() => pollStatus(token), 3000);
    return;
  }
  if (token !== state.pollToken) return;
  showMessage("genel-hata", "");
  const previousState = state.job ? state.job.status.state : null;
  state.job = data;
  renderJob(data);
  const current = data.status.state;
  if (current === "queued" || current === "running") {
    setTimeout(() => pollStatus(token), POLL_MS);
  } else if (previousState !== current) {
    loadJobList(state.jobId);                          // listedeki durum etiketi güncellensin
    if (state.tab === "sonuc") ensureResults();
  }
}

// ------------------------------------------------------------------ 2 Durum ve uyarılar
function renderJob(data) {
  const empty = !data;
  show($("durum-bos"), empty);
  show($("durum-icerik"), !empty);
  show($("mock-etiketi"), Boolean(data && data.mock));
  const chip = $("is-durum-etiketi");
  show(chip, !empty);
  if (empty) {
    renderSealPanel();
    renderLabPanel();
    return;
  }
  const status = data.status;
  chip.textContent = STATE_TR[status.state] || status.state;
  chip.className = "etiket etiket-" + status.state;

  const percent = Math.max(0, Math.min(100, Number(status.progress) || 0));
  const bar = $("ilerleme");
  bar.setAttribute("aria-valuenow", String(percent));
  bar.className = "ilerleme durum-" + status.state;
  $("ilerleme-dolgu").style.width = percent + "%";
  $("ilerleme-yuzde").textContent = percent + "%";
  setTextIfChanged($("durum-mesaj"), status.message || "");

  const notice = $("durum-sahte");
  show(notice, data.mock);
  notice.textContent = data.mock ? (data.job.notes || "SAHTE VERİ (mock)") : "";

  renderWarnings(data.warnings || []);
  renderSummary(data);
  renderSealPanel();
  renderLabPanel();
}

/** aria-live alanında aynı metni tekrar yazıp ekran okuyucuyu rahatsız etmemek için. */
function setTextIfChanged(node, text) {
  if (node.textContent !== text) node.textContent = text;
}

function renderWarnings(warnings) {
  const list = $("uyari-listesi");
  clear(list);
  const sorted = [...warnings].sort((a, b) => (LEVEL_ORDER[a.level] ?? 9) - (LEVEL_ORDER[b.level] ?? 9));
  for (const warning of sorted) {
    const level = LEVEL_TR[warning.level] ? warning.level : "info";
    list.append(el("li", { class: "uyari uyari-" + level },
      el("span", { class: "uyari-duzey" }, LEVEL_TR[level]),
      el("span", { class: "uyari-kod" }, warning.code),
      warning.message));
  }
  show($("uyari-yok"), warnings.length === 0 && ["done", "error"].includes(state.job.status.state));
}

function renderSummary(data) {
  const job = data.job || {};
  const summary = data.summary || {};
  const arms = job.arms ? Object.entries(job.arms).map(([k, v]) => `${k}: ${v}`).join(", ") : "—";
  const armCounts = Object.entries(summary.arms || {}).map(([k, v]) => `${k}: ${v}`).join(", ") || "—";
  const rows = [
    ["İş adı", job.name], ["Kimlik", data.job_id], ["Oluşturulma", formatDate(job.created_at)],
    ["Hedef", job.target], ["k", job.k], ["Kol sayıları (istenen)", arms],
    ["Dizi uzunluğu", job.sequence ? job.sequence.length : "—"], ["UniProt", job.uniprot || "—"],
    ["Bölge", job.region ? job.region.join("–") : "—"],
    ["Aktif bölge", (job.site && job.site.active || []).join(", ") || "—"],
    ["Temas kalıntıları", (job.site && job.site.binding || []).join(", ") || "—"],
    ["Varyant sayısı", formatNumber(summary.n_variants)], ["Seçilen sayısı", formatNumber(summary.n_selected)],
    ["Seçilen (kol bazında)", armCounts], ["Mühürlü", data.sealed ? "evet" : "hayır"],
    ["Tohum (seed)", job.seed],
  ];
  const list = $("ozet-liste");
  clear(list);
  for (const [label, value] of rows) {
    list.append(el("dt", null, label), el("dd", null, value === undefined || value === null ? "—" : value));
  }
}

// ------------------------------------------------------------------ 1 Girdi
/** Formu okuyup iş tanımı (job.json biçiminde) üretir. Hata varsa Error fırlatır. */
function readSpec() {
  const name = $("g-ad").value.trim();
  if (!name) throw new Error("İş adı gerekli.");
  const sequence = $("g-dizi").value.replace(/\s+/g, "").toUpperCase();
  const uniprot = $("g-uniprot").value.trim();
  if (!sequence && !uniprot) throw new Error("Dizi veya UniProt kimliğinden en az biri gerekli.");
  if (sequence && !/^[ACDEFGHIKLMNPQRSTVWY]+$/.test(sequence)) {
    throw new Error("Dizi yalnız 20 standart amino asit harfi içermeli (ACDEFGHIKLMNPQRSTVWY).");
  }
  const start = $("g-bolge-bas").value, end = $("g-bolge-son").value;
  let region = null;
  if (start || end) {
    if (!(start && end)) throw new Error("Bölge için başlangıç ve sonu birlikte girin.");
    if (Number(start) > Number(end)) throw new Error("Bölge başlangıcı sonundan büyük olamaz.");
    region = [parseInt(start, 10), parseInt(end, 10)];
  }
  const source = $("g-yapi-kaynak").value;
  const path = $("g-yapi-yol").value.trim();
  if (source === "upload" && !path) throw new Error("Yerel yapı dosyası için dosya yolu girin.");
  const k = parseInt($("g-k").value, 10);
  if (!(k >= 1)) throw new Error("k en az 1 olmalı.");
  const safety = $("g-guvenlik").value;
  return {
    name,
    sequence: sequence || null,
    uniprot: uniprot || null,
    region,
    structure: { source, path: source === "upload" ? path : null },
    site: { active: parseIntList($("g-aktif").value, "Aktif bölge"), binding: parseIntList($("g-temas").value, "Temas") },
    target: $("g-hedef").value,
    k,
    arms: {
      zs_rank: parseInt($("g-kol-zs").value, 10) || 0,
      activity: parseInt($("g-kol-akt").value, 10) || 0,
      stab: parseInt($("g-kol-stab").value, 10) || 0,
      random: parseInt($("g-kol-rnd").value, 10) || 0,
    },
    exclude_positions: parseIntList($("g-haric-konum").value, "Dışlanacak konumlar"),
    exclude_variants: $("g-haric-varyant").value.split(/[,\s;]+/).filter(Boolean).map((v) => v.toUpperCase()),
    safety_filter_angstrom: safety === "" ? null : Number(safety),
    evidence: { mpnn: Boolean($("g-kanit-mpnn").checked) },
    seed: parseInt($("g-seed").value, 10) || 0,
  };
}

async function submitJob(event) {
  event.preventDefault();
  showMessage("girdi-hata", "");
  let spec;
  try {
    spec = readSpec();
  } catch (err) {
    showMessage("girdi-hata", err.message);
    return;
  }
  const button = $("btn-calistir");
  button.disabled = true;
  try {
    const result = await api("POST", "/api/jobs", spec);
    await loadJobList(result.job_id);
    await setJob(result.job_id);
    goToTab("durum");
  } catch (err) {
    showMessage("girdi-hata", err.message);
  } finally {
    button.disabled = false;
  }
}

// ------------------------------------------------------------------ 3 Sonuç tablosu
function ensureResults() {
  const ready = state.job && state.job.status.state === "done";
  show($("sonuc-bos"), !ready);
  show($("sonuc-icerik"), Boolean(ready));
  if (!ready) {
    $("sonuc-bos").textContent = state.jobId
      ? "Sonuç henüz hazır değil (iş tamamlanınca burada görünür)."
      : "Sonuç yok: önce bir iş seçin.";
    return;
  }
  if (state.loadedResultsFor !== state.jobId) {
    state.loadedResultsFor = state.jobId;
    state.table = { sort: null, desc: false, offset: 0, limit: Number($("s-sayfa-boyut").value), q: "", maxRank: "", onlySelected: false };
    $("s-ara").value = "";
    $("s-maxrank").value = "";
    $("s-yalniz-secili").checked = false;
    loadVariants();
    loadSelection();
  }
}

async function loadVariants() {
  const t = state.table;
  const params = new URLSearchParams({ limit: t.limit, offset: t.offset });
  if (t.sort) { params.set("sort", t.sort); if (t.desc) params.set("desc", "1"); }
  if (t.q) params.set("q", t.q);
  if (t.maxRank) params.set("max_rank", t.maxRank);
  if (t.onlySelected) params.set("only_selected", "1");
  const requestNo = ++state.tableRequest;
  try {
    const data = await api("GET", `/api/jobs/${state.jobId}/variants?${params}`);
    if (requestNo !== state.tableRequest) return;   // daha yeni bir istek var
    showMessage("genel-hata", "");
    renderVariantTable(data);
  } catch (err) {
    showMessage("genel-hata", err.message);
  }
}

function renderVariantTable(data) {
  const columns = [...data.columns, "selected_arms"];
  show($("ek-kanit-notu"), columns.some((c) => EVIDENCE_COLUMNS.includes(c)));
  const head = $("varyant-baslik");
  clear(head);
  const headRow = el("tr");
  for (const column of columns) {
    const label = COLUMN_LABELS[column] || column;
    const th = el("th", { scope: "col", "data-kolon": column });
    if (column === "selected_arms") {
      th.append(label);
    } else {
      const sorted = state.table.sort === column;
      th.setAttribute("aria-sort", sorted ? (state.table.desc ? "descending" : "ascending") : "none");
      const button = el("button", { type: "button", class: "sirala", title: "Sırala" }, label);
      button.addEventListener("click", () => sortBy(column));
      th.append(button);
    }
    headRow.append(th);
  }
  head.append(headRow);

  const body = $("varyant-govde");
  clear(body);
  for (const row of data.rows) {
    const tr = el("tr", { class: row.selected_arms.length ? "secili" : null });
    for (const column of columns) {
      tr.append(variantCell(column, row));
    }
    body.append(tr);
  }
  if (data.rows.length === 0) {
    body.append(el("tr", null, el("td", { colspan: columns.length }, "Bu süzgeçle eşleşen varyant yok.")));
  }
  const from = data.total === 0 ? 0 : data.offset + 1;
  const to = Math.min(data.offset + data.limit, data.total);
  $("tablo-bilgi").textContent = `${data.total} / ${data.total_all} varyant (${from}–${to} gösteriliyor)`;
  const pages = Math.max(1, Math.ceil(data.total / data.limit));
  $("sayfa-bilgi").textContent = `Sayfa ${Math.floor(data.offset / data.limit) + 1} / ${pages}`;
  $("btn-onceki").disabled = data.offset <= 0;
  $("btn-sonraki").disabled = data.offset + data.limit >= data.total;
}

function variantCell(column, row) {
  if (column === "selected_arms") {
    const cell = el("td");
    for (const arm of row.selected_arms) cell.append(el("span", { class: "kol-rozet" }, arm));
    return cell;
  }
  const value = row[column];
  return el("td", { class: typeof value === "number" ? "sayi" : null }, formatNumber(value));
}

function sortBy(column) {
  const t = state.table;
  if (t.sort === column) {
    t.desc = !t.desc;
  } else {
    t.sort = column;
    t.desc = column.startsWith("skor_") || SCORE_DESC_COLUMNS.includes(column);   // skor büyükse iyi; sıra küçükse iyi
  }
  t.offset = 0;
  loadVariants();
}

async function loadSelection() {
  try {
    const data = await api("GET", `/api/jobs/${state.jobId}/selection`);
    const head = $("secim-baslik");
    clear(head);
    head.append(el("tr", null, ...data.columns.map((c) => el("th", { scope: "col" }, COLUMN_LABELS[c] || c))));
    const body = $("secim-govde");
    clear(body);
    for (const row of data.rows) {
      body.append(el("tr", null, ...data.columns.map((c) =>
        el("td", { class: typeof row[c] === "number" ? "sayi" : null }, formatNumber(row[c])))));
    }
  } catch (err) {
    showMessage("genel-hata", err.message);
  }
}

function setupResultControls() {
  let timer = null;
  $("s-ara").addEventListener("input", () => {            // yazmayı bitirince ara
    clearTimeout(timer);
    timer = setTimeout(() => { state.table.q = $("s-ara").value; state.table.offset = 0; loadVariants(); }, 300);
  });
  $("s-maxrank").addEventListener("change", () => { state.table.maxRank = $("s-maxrank").value; state.table.offset = 0; loadVariants(); });
  $("s-yalniz-secili").addEventListener("change", () => { state.table.onlySelected = $("s-yalniz-secili").checked; state.table.offset = 0; loadVariants(); });
  $("s-sayfa-boyut").addEventListener("change", () => { state.table.limit = Number($("s-sayfa-boyut").value); state.table.offset = 0; loadVariants(); });
  $("btn-onceki").addEventListener("click", () => { state.table.offset = Math.max(0, state.table.offset - state.table.limit); loadVariants(); });
  $("btn-sonraki").addEventListener("click", () => { state.table.offset += state.table.limit; loadVariants(); });
}

// ------------------------------------------------------------------ 4 Mühür ve rapor
function renderSealPanel() {
  const data = state.job;
  show($("muhur-bos"), !data);
  show($("muhur-icerik"), Boolean(data));
  if (!data) return;
  const notice = $("muhur-sahte");
  show(notice, data.mock);
  notice.textContent = data.mock ? (data.job.notes || "SAHTE VERİ (mock)") : "";

  const box = $("muhur-durum");
  clear(box);
  const done = data.status.state === "done";
  if (data.sealed && data.seal) {
    box.append(el("p", null, el("span", { class: "etiket etiket-sealed" }, "Mühürlü")),
      el("p", null, `Mühür zamanı: ${formatDate(data.seal.sealed_at)} · Sürüm: ${data.seal.tool_version}`),
      el("p", null, "İş özeti (job_sha256):"), el("p", { class: "sha" }, data.seal.job_sha256));
    const table = el("table", null, el("thead", null, el("tr", null, el("th", null, "Dosya"), el("th", null, "sha256"))));
    const body = el("tbody");
    for (const [file, hash] of Object.entries(data.seal.files || {})) {
      body.append(el("tr", null, el("td", null, file), el("td", { class: "sha" }, hash)));
    }
    table.append(body);
    box.append(el("div", { class: "tablo-kap" }, table));
  } else {
    box.append(el("p", null, done ? "Liste henüz mühürlenmedi." : "İş tamamlanmadan mühürlenemez."));
  }
  $("btn-muhur").disabled = !done || data.sealed;

  renderReportLinks(data);
}

function renderReportLinks(data) {
  const files = (data.summary && data.summary.files) || [];
  const base = `/api/jobs/${data.job_id}`;
  const reports = $("rapor-baglantilar");
  clear(reports);
  for (const ext of ["md", "html", "pdf"]) {
    const item = el("li");
    if (files.includes(`report.${ext}`)) {
      item.append(el("a", { href: `${base}/report.${ext}`, target: "_blank", rel: "noopener" }, `report.${ext} (aç)`),
        " · ", el("a", { href: `${base}/report.${ext}?indir=1` }, "indir"));
    } else {
      item.append(`report.${ext}: ${ext === "pdf" ? "üretilmedi (isteğe bağlı)" : "henüz yok"}`);
    }
    reports.append(item);
  }
  $("btn-onizle").disabled = !files.includes("report.html");
  const downloads = $("dosya-baglantilar");
  clear(downloads);
  for (const name of files) {
    downloads.append(el("li", null, el("a", { href: `${base}/download/${name}` }, name)));
  }
}

async function sealJob() {
  showMessage("muhur-hata", "");
  if (!window.confirm("Liste mühürlenecek ve sonradan değiştirilemeyecek. Devam edilsin mi?")) return;
  $("btn-muhur").disabled = true;
  try {
    await api("POST", `/api/jobs/${state.jobId}/seal`);
    await setJob(state.jobId);
    loadJobList(state.jobId);
  } catch (err) {
    showMessage("muhur-hata", err.message);
    renderSealPanel();
  }
}

function previewReport() {
  const frame = $("rapor-cerceve");
  frame.src = `/api/jobs/${state.jobId}/report.html`;
  show(frame, true);
}

// ------------------------------------------------------------------ 5 Islak lab
function renderLabPanel() {
  const hasJob = Boolean(state.job);
  show($("lab-is-yok"), !hasJob);
  const hasEvidence = hasJob && Boolean(state.job.job && state.job.job.evidence && state.job.job.evidence.mpnn) && state.job.status.state === "done";
  show($("o-ek-kanit-kap"), hasEvidence);
  $("btn-olcum").disabled = !hasJob || state.job.status.state !== "done";
}

async function loadComparison() {
  const jobId = state.jobId;
  const files = (state.job && state.job.summary && state.job.summary.files) || [];
  if (!files.includes("comparison.json")) {          // dosya yoksa gereksiz (404 veren) istek atılmaz
    const area = $("karsilastirma-alan");
    clear(area);
    area.append(el("p", { class: "bos-mesaj" }, "Henüz karşılaştırma yok."));
    return;
  }
  try {
    const data = await api("GET", `/api/jobs/${jobId}/comparison`);
    if (jobId === state.jobId) renderComparison(data);
  } catch (err) {
    if (jobId !== state.jobId) return;
    if (err.status === 404) {
      const area = $("karsilastirma-alan");
      clear(area);
      area.append(el("p", { class: "bos-mesaj" }, "Henüz karşılaştırma yok."));
    } else {
      showMessage("olcum-hata", err.message);
    }
  }
}

async function submitMeasurements(event) {
  event.preventDefault();
  showMessage("olcum-hata", "");
  show($("olcum-bilgi"), false);
  const file = $("o-dosya").files[0];
  if (!file) { showMessage("olcum-hata", "Bir CSV dosyası seçin."); return; }
  const form = new FormData();
  form.append("file", file);
  form.append("threshold", $("o-esik").value || "1.5");
  if ($("o-ek-kanit").checked) form.append("include_evidence", "1");
  const button = $("btn-olcum");
  button.disabled = true;
  try {
    const result = await api("POST", `/api/jobs/${state.jobId}/measurements`, form);
    let text = `${result.n_rows} ölçüm satırı içe alındı ve karşılaştırıldı.`;
    if (!result.sealed) text += " Dikkat: liste mühürlenmeden karşılaştırma yapıldı; önce mühürlemeniz önerilir.";
    const info = $("olcum-bilgi");
    info.textContent = text;
    show(info, true);
    renderComparison(result.comparison);
    await setJob(state.jobId);
  } catch (err) {
    showMessage("olcum-hata", err.message);
  } finally {
    renderLabPanel();
  }
}

function textOf(value) {
  if (value === null || value === undefined) return "";
  if (Array.isArray(value)) return value.map(textOf).join(" ");
  if (typeof value === "object") return value.message || value.reason || JSON.stringify(value);
  return String(value);
}

/** [alt, üst] çiftini "[a; b]" olarak yazar (boşsa "—"). */
function intervalText(pair) {
  if (!Array.isArray(pair) || pair[0] === null || pair[1] === null) return "—";
  return `[${formatNumber(pair[0])}; ${formatNumber(pair[1])}]`;
}

function yesNo(value) {
  if (value === null || value === undefined) return "—";
  return value ? "evet" : "hayır";
}

function simpleTable(headers, rows) {
  const head = el("tr", null, ...headers.map((h) => el("th", { scope: "col" }, h)));
  const body = el("tbody", null, ...rows.map((cells) =>
    el("tr", null, ...cells.map((c) => el("td", { class: typeof c === "number" ? "sayi" : null },
      typeof c === "number" ? formatNumber(c) : c)))));
  return el("div", { class: "tablo-kap" }, el("table", null, el("thead", null, head), body));
}

/** comparison.json'u gösterir. Alan adları mcrc_tool.compare.compare çıktısıyla aynıdır. */
function renderComparison(cmp) {
  const area = $("karsilastirma-alan");
  clear(area);
  if (!cmp || typeof cmp !== "object") {
    area.append(el("p", { class: "bos-mesaj" }, "Henüz karşılaştırma yok."));
    return;
  }
  renderBlockNotice(area, cmp);
  renderComparisonSummary(area, cmp);
  renderControls(area, cmp.controls || {});
  renderComparisonWarnings(area, cmp.warnings || []);
  const arms = Object.entries(cmp.arms || {});
  if (arms.length) {
    area.append(el("h4", null, "Skor (kol) başına Spearman ρ ve AUC"), rhoTable(arms));
    area.append(el("h4", null, "Kol başına S_k ve H_k"),
      el("p", { class: "ipucu" }, "S_k: kolun KENDİ skoruyla, ölçülenler içinde ilk k varyantta en az biri eşiği geçti mi. " +
        "H_k: ilk k içinde kaç varyant eşiği geçti. Rastgele beklenti ölçülen kümeden hesaplanır."),
      topKTable(arms));
  }
  if (cmp.note) area.append(el("p", { class: "ipucu" }, cmp.note));
  area.append(el("details", { class: "ham-json" }, el("summary", null, "Ham sonuç (JSON)"),
    el("pre", null, JSON.stringify(cmp, null, 2))));
}

/** Kontrol denetimi: engel varsa en üstte, çok görünür bir kutu. */
function renderBlockNotice(area, cmp) {
  if (cmp.interpret_blocked) {
    const reasons = Array.isArray(cmp.block_reasons) ? cmp.block_reasons : [];
    const box = el("div", { class: "engel-kutusu", role: "alert" },
      el("strong", null, "Yorumlama engellendi (interpret_blocked)"),
      "Pozitif veya ölü kontrol denetimi başarısız; aşağıdaki sonuçlar yorumlanmamalıdır.");
    if (reasons.length) box.append(el("ul", null, ...reasons.map((r) => el("li", null, textOf(r)))));
    area.append(box);
  } else if (cmp.interpret_blocked === false) {
    area.append(el("div", { class: "engel-yok" }, "Kontrol denetimi: yorumlamayı engelleyen durum bulunmadı."));
  }
}

function renderComparisonSummary(area, cmp) {
  const rows = [["Eşik (WT'ye oran)", cmp.threshold], ["Ölçülen varyant", cmp.n_measured],
    ["Eşiği geçen", cmp.n_hits], ["Farklı konum", cmp.n_positions], ["Skor tablosunda bulunmayan", cmp.n_unmatched]];
  const list = el("dl", { class: "ozet-liste" });
  for (const [label, value] of rows) list.append(el("dt", null, label), el("dd", null, formatNumber(value)));
  area.append(list);
}

function renderControls(area, controls) {
  const entries = Object.entries(controls);
  if (!entries.length) return;
  const typeTr = { pos: "pozitif", neg: "ölü (negatif)" };
  area.append(el("h4", null, "Kontroller"),
    simpleTable(["Kontrol", "Tür", "Oran"], entries.map(([name, c]) => [name, typeTr[c.type] || c.type, c.ratio])));
}

function renderComparisonWarnings(area, warnings) {
  if (!warnings.length) return;
  const list = el("ul", { class: "uyari-listesi" });
  for (const w of warnings) {
    const level = LEVEL_TR[w && w.level] ? w.level : "warn";
    list.append(el("li", { class: "uyari uyari-" + level },
      el("span", { class: "uyari-duzey" }, LEVEL_TR[level]),
      el("span", { class: "uyari-kod" }, (w && w.code) || ""), textOf(w)));
  }
  area.append(el("h4", null, "Karşılaştırma uyarıları"), list);
}

function rhoTable(arms) {
  return simpleTable(
    ["Kol", "n", "Eşiği geçen", "Konum", "ρ", "ρ %95 GA (varyant)", "ρ %95 GA (konum)", "AUC"],
    arms.map(([name, o]) => {
      const sp = o.spearman || {};
      return [name, o.n, o.n_hits, o.n_positions, sp.rho === null || sp.rho === undefined ? "—" : sp.rho,
        intervalText(sp.ci_variant), intervalText(sp.ci_position), o.auc === null || o.auc === undefined ? "—" : o.auc];
    }));
}

function topKTable(arms) {
  const rows = [];
  for (const [name, o] of arms) {
    for (const t of o.top_k || []) {
      rows.push([name, t.k, t.k_eff, yesNo(t.S), t.H, t.best_ratio === null ? "—" : t.best_ratio,
        t.expected_h === null ? "—" : t.expected_h, t.expected_s === null ? "—" : t.expected_s,
        t.p_h_ge_obs === null ? "—" : t.p_h_ge_obs,
        (t.top_variants || []).join(", ") + (t.tie_at_cutoff ? " (kesimde eşit skor var)" : "")]);
    }
  }
  return simpleTable(["Kol", "k", "Kullanılan k", "S_k", "H_k", "En iyi oran",
    "Beklenen H (rastgele)", "Beklenen S (rastgele)", "P(H ≥ gözlenen)", "İlk k varyant"], rows);
}

// ------------------------------------------------------------------ plaka analizi
async function submitPlate(event) {
  event.preventDefault();
  showMessage("plaka-hata", "");
  const file = $("p-dosya").files[0];
  if (!file) { showMessage("plaka-hata", "Bir CSV veya XLSX dosyası seçin."); return; }
  const form = new FormData();
  form.append("file", file);
  form.append("wt", $("p-wt").value || "WT");
  form.append("empty", $("p-ev").value.trim());   // boş = boş vektör çıkarma yok
  form.append("window_start", $("p-pen-bas").value);
  form.append("window_end", $("p-pen-son").value);
  form.append("path_cm", $("p-yol").value);
  form.append("min_r2", $("p-r2").value);
  form.append("n_boot", $("p-boot").value);
  form.append("seed", $("p-seed").value);
  const button = $("btn-plaka");
  button.disabled = true;
  try {
    const result = await api("POST", "/api/plate/analyze", form);
    renderPlateTable(result.rows);
  } catch (err) {
    showMessage("plaka-hata", err.message);
  } finally {
    button.disabled = false;
  }
}

function renderPlateTable(rows) {
  const table = $("plaka-tablosu");
  const head = $("plaka-baslik");
  const body = $("plaka-govde");
  clear(head);
  clear(body);
  if (!rows.length) { show(table, false); showMessage("plaka-hata", "Sonuç satırı yok."); return; }
  const columns = Object.keys(rows[0]);
  head.append(el("tr", null, ...columns.map((c) => el("th", { scope: "col" }, c))));
  for (const row of rows) {
    body.append(el("tr", null, ...columns.map((c) =>
      el("td", { class: typeof row[c] === "number" ? "sayi" : null }, formatNumber(row[c])))));
  }
  show(table, true);
}

// ------------------------------------------------------------------ yetenekler (ek kanıt kullanılabilir mi?)
async function loadCapabilities() {
  try {
    state.caps = await api("GET", "/api/capabilities");
  } catch (err) {
    state.caps = null;
    return;
  }
  const mpnn = state.caps.evidence && state.caps.evidence.mpnn;
  const box = $("g-kanit-mpnn");
  if (mpnn && !mpnn.available) {
    box.checked = false;
    box.disabled = true;
    $("g-kanit-not").textContent = "Kullanılamıyor: " + mpnn.reason;
    show($("g-kanit-not"), true);
  } else {
    box.disabled = false;
    show($("g-kanit-not"), false);
  }
  if (mpnn && mpnn.label) $("g-kanit-etiket").textContent = mpnn.label + ". Varsayılan sıralamayı ve seçimi değiştirmez.";
}

// ------------------------------------------------------------------ 6 Tasarım hesaplayıcı
const DESIGN_FIELDS = [["t-n1", "n1", "int"], ["t-n2", "n2", "int"], ["t-p1", "p1", "num"], ["t-p2", "p2", "num"], ["t-alpha", "alpha", "num"],
  ["t-hedef-guc", "target_power", "num"], ["t-n-max", "n_max", "int"], ["t-n-sec", "n_select", "int"]];
let designDefaultsLoaded = false;

async function ensureDesignDefaults() {
  if (designDefaultsLoaded) return;
  try {
    const data = await api("GET", "/api/design/defaults");
    designDefaultsLoaded = true;
    const d = data.defaults || {};
    for (const [id, key] of DESIGN_FIELDS) if (d[key] !== undefined) $(id).placeholder = String(d[key]);
    if (d.p_good) $("t-p-iyi").placeholder = d.p_good.join(", ");
    if (data.note) $("tasarim-varsayim-notu").textContent = data.note + " Boş bıraktığınız alanlar varsayılanla doldurulur ve sonuçta listelenir.";
  } catch (err) { /* yer tutucular statik kalır */ }
}

function fillDesignDefaults() {
  for (const [id] of DESIGN_FIELDS) $(id).value = $(id).placeholder;
  $("t-p-iyi").value = $("t-p-iyi").placeholder;
  $("t-yon").value = "";
}

/** Formdan tasarım girdilerini okur; boş alanlar gönderilmez (sunucu varsayılanı doldurur ve bildirir). */
function readDesignInput() {
  const body = {};
  for (const [id, key, kind] of DESIGN_FIELDS) {
    const text = $(id).value.trim();
    if (text === "") continue;
    const value = kind === "int" ? Number(text) : Number(text.replace(",", "."));
    if (Number.isNaN(value)) throw new Error(`'${key}' için geçerli bir sayı girin.`);
    body[key] = value;
  }
  if ($("t-yon").value) body.alternative = $("t-yon").value;
  const list = $("t-p-iyi").value.trim();
  if (list) {
    body.p_good = list.split(/[;\s,]+/).filter(Boolean).map((x) => Number(x.replace(",", ".")));
    if (body.p_good.some((x) => Number.isNaN(x))) throw new Error("'Varyant başına iyi olma olasılıkları' yalnız sayı içermeli.");
  }
  return body;
}

async function submitDesign(event) {
  event.preventDefault();
  showMessage("tasarim-hata", "");
  let body;
  try { body = readDesignInput(); } catch (err) { showMessage("tasarim-hata", err.message); return; }
  const button = $("btn-tasarim-hesapla");
  button.disabled = true;
  try {
    renderDesign(await api("POST", "/api/design/calc", body));
  } catch (err) {
    show($("tasarim-sonuc"), false);
    showMessage("tasarim-hata", err.message);
  } finally {
    button.disabled = false;
  }
}

function pct(x) { return x === null || x === undefined ? "—" : "%" + (100 * x).toFixed(1); }

function renderDesign(r) {
  show($("tasarim-sonuc"), true);
  const warnings = r.warnings || [];
  const notComparable = warnings.find((w) => w.code === "NOT_COMPARABLE");
  const box = $("tasarim-kiyaslanamaz");
  box.textContent = notComparable ? notComparable.message : "";
  show(box, Boolean(notComparable));
  const list = $("tasarim-uyarilar");
  clear(list);
  for (const w of warnings.filter((x) => x.code !== "NOT_COMPARABLE")) {
    const level = LEVEL_TR[w.level] ? w.level : "info";
    list.append(el("li", { class: "uyari uyari-" + level }, el("span", { class: "uyari-duzey" }, LEVEL_TR[level]), el("span", { class: "uyari-kod" }, w.code), w.message));
  }
  const a = r.at_least_one || { rows: [], n_for_target: [] };
  const head = $("tasarim-en-az-bir-baslik");
  const body = $("tasarim-en-az-bir-govde");
  clear(head); clear(body);
  head.append(el("tr", null, ...[`p (iyi olma olasılığı)`, `n = ${a.n} seçimde en az bir iyi`, "Beklenen iyi sayısı", `Hedef ${pct((r.inputs || {}).target_prob)} için gereken n`].map((h) => el("th", { scope: "col" }, h))));
  a.rows.forEach((row, i) => {
    const need = (a.n_for_target || [])[i];
    body.append(el("tr", null, el("td", { class: "sayi" }, formatNumber(row.p)), el("td", { class: "sayi" }, pct(row.prob)),
      el("td", { class: "sayi" }, formatNumber(row.expected_good)), el("td", { class: "sayi" }, need && need.n !== null ? String(need.n) : "—")));
  });
  const pw = r.power || {};
  fillDl($("tasarim-guc"), [["Tasarım", `${pw.n1} vs ${pw.n2}`], ["Varsayım (p1 / p2)", `${formatNumber(pw.p1)} / ${formatNumber(pw.p2)}`],
    ["Sınama", `${pw.alternative === "two-sided" ? "iki yönlü" : "tek yönlü"} kesin Fisher, alfa ${formatNumber(pw.alpha)}`], ["Güç", pct(pw.power)],
    ["Karşılaştırılabilir mi", pw.comparable ? "evet (hedef güce ulaşıyor)" : "HAYIR (güç hedefin altında)"],
    ["Yöntem", pw.method || "—"], ["Fark yokken yanlış reddetme (p1 = p2 = ortalama)", pct(pw.type1_error_at_mean_p)]]);
  const rn = r.required_n || {};
  const md = r.min_detectable_p1 || {};
  fillDl($("tasarim-gereken-n"), rn.reached
    ? [["Hedef güçte ilk geçiş (kol başına)", `n1 = ${rn.n1}, n2 = ${rn.n2} (güç ${pct(rn.power_at_n)})`],
       ["Kararlı değer (sonrasında hep üstte)", rn.n1_stable ? `n1 = ${rn.n1_stable}, n2 = ${rn.n2_stable}` : "arama sınırı içinde yok"],
       ["Mevcut n ile ayırt edilebilen en küçük p1 (p2 sabit)", md.p1 === null || md.p1 === undefined ? (md.note || "—") : formatNumber(md.p1)]]
    : [["Sonuç", rn.reason || "hesaplanamadı"]]);
  $("tasarim-not").textContent = r.note || "";
  const inp = r.inputs || {};
  fillDl($("tasarim-girdiler"), Object.entries(inp).map(([k, v]) => [k + ((r.defaults_used || []).includes(k) ? " (varsayılan)" : " (sizin değeriniz)"), Array.isArray(v) ? v.join(", ") : v]));
}

function fillDl(dl, rows) {
  clear(dl);
  for (const [label, value] of rows) dl.append(el("dt", null, label), el("dd", null, value === undefined || value === null ? "—" : value));
}

// ------------------------------------------------------------------ 7 İkinci tur
function renderRound2Panel() {
  const hasJob = Boolean(state.job);
  const ready = hasJob && state.job.status.state === "done";
  show($("r2-is-yok"), !ready);
  show($("r2-icerik"), ready);
  if (!ready) $("r2-is-yok").textContent = hasJob ? "İş tamamlanınca ikinci tur kullanılabilir." : "Önce bir iş seçin ve ilk tur ölçümlerini yükleyin (5 Islak lab).";
  updateRound2Strategy();
}

let lastRound2Strategy = "static";
function updateRound2Strategy() {
  const strategy = $("r2-strateji").value;
  if (strategy !== lastRound2Strategy) { $("r2-deneysel").checked = false; lastRound2Strategy = strategy; }   // strateji değişince deneysel onayı yeniden istenir
  const experimentalStrategy = strategy === "hot" || strategy === "gpucb";
  show($("r2-hot-alan"), experimentalStrategy);
  show($("r2-hot-uyari"), strategy === "hot");
  show($("r2-gpucb-uyari"), strategy === "gpucb");
  show($("r2-gpucb-not"), strategy === "gpucb");
  if (!experimentalStrategy) $("r2-deneysel").checked = false;
  $("btn-tur2").disabled = experimentalStrategy && !$("r2-deneysel").checked;   // hot ve gpucb, deneysel bayrağı olmadan çalıştırılamaz
}

async function loadRound2() {
  const jobId = state.jobId;
  const files = (state.job && state.job.summary && state.job.summary.files) || [];
  if (!files.includes("round2.json")) { show($("r2-sonuc"), false); return; }
  try {
    const data = await api("GET", `/api/jobs/${jobId}/round2`);
    if (jobId === state.jobId) renderRound2(data);
  } catch (err) {
    if (jobId === state.jobId) show($("r2-sonuc"), false);   // 404: henüz üretilmedi
  }
}

async function submitRound2(event) {
  event.preventDefault();
  showMessage("r2-hata", "");
  let body;
  try {
    body = { strategy: $("r2-strateji").value, n: parseInt($("r2-n").value, 10), experimental: $("r2-deneysel").checked,
      exclude_low_plddt: $("r2-dusuk-plddt").checked, exclude_positions: parseIntList($("r2-haric-konum").value, "Dışlanacak konumlar"),
      exclude_variants: $("r2-haric-varyant").value.split(/[,\s;]+/).filter(Boolean).map((v) => v.toUpperCase()) };
    const cap = $("r2-konum-sinir").value;
    if (cap !== "") body.max_per_position = parseInt(cap, 10);
    if (Number.isNaN(body.n)) throw new Error("Liste boyutu bir tamsayı olmalı.");
  } catch (err) { showMessage("r2-hata", err.message); return; }
  const button = $("btn-tur2");
  button.disabled = true;
  try {
    renderRound2(await api("POST", `/api/jobs/${state.jobId}/round2`, body));
    await setJob(state.jobId);
  } catch (err) {
    show($("r2-sonuc"), false);
    showMessage("r2-hata", err.message);
  } finally {
    button.disabled = false;
  }
}

function renderRound2(r) {
  show($("r2-sonuc"), true);
  const list = $("r2-uyarilar");
  clear(list);
  for (const w of r.warnings || []) {
    const level = LEVEL_TR[w.level] ? w.level : "info";
    list.append(el("li", { class: "uyari uyari-" + level }, el("span", { class: "uyari-duzey" }, LEVEL_TR[level]), el("span", { class: "uyari-kod" }, w.code), w.message));
  }
  const ex = r.excluded || {};
  fillDl($("r2-ozet"), [["Strateji", r.strategy + (r.experimental ? " (DENEYSEL)" : "")], ["Konum başına en çok", r.params && r.params.max_per_position !== null ? r.params.max_per_position : "sınır yok"],
    ["Ölçülen ve dışlanan", ex.measured], ...(ex.no_embedding !== undefined ? [["Gömmesi olmayan (gpucb)", ex.no_embedding]] : []), ["Güvenlik süzgeci ile dışlanan", ex.safety_filter], ["İş içinde dışlanan", ex.excluded_in_job], ["Kullanıcı dışlaması", ex.excluded_by_user],
    ["Uygun aday", r.n_eligible], ...(r.gpucb ? [["gpucb etiket sayısı (ölçülmüş varyant)", r.gpucb.n_labels], ["gpucb gömme dosyası (SHA-256)", r.gpucb.embedding_sha256]] : []),
    ["Liste özeti (SHA-256)", r.list_sha256]]);
  const head = $("r2-baslik");
  const body = $("r2-govde");
  clear(head); clear(body);
  const cols = ["arm", "order", "variant", "position", "rank_in_arm", "score", "bonus", "reason"];
  head.append(el("tr", null, ...cols.map((c) => el("th", { scope: "col" }, COLUMN_LABELS[c] || c))));
  for (const row of r.rows || []) body.append(el("tr", null, ...cols.map((c) => el("td", { class: typeof row[c] === "number" ? "sayi" : null }, formatNumber(row[c])))));
  const base = `/api/jobs/${state.jobId}/download`;
  const links = $("r2-indir");
  clear(links);
  links.append(el("li", null, el("a", { href: `${base}/round2.csv` }, "round2.csv")), el("li", null, el("a", { href: `${base}/round2.json` }, "round2.json")));
}

// ------------------------------------------------------------------ başlangıç
async function init() {
  setupTabs();
  setupResultControls();
  $("form-girdi").addEventListener("submit", submitJob);
  $("form-olcum").addEventListener("submit", submitMeasurements);
  $("form-plaka").addEventListener("submit", submitPlate);
  $("btn-muhur").addEventListener("click", sealJob);
  $("btn-onizle").addEventListener("click", previewReport);
  $("btn-liste-yenile").addEventListener("click", () => loadJobList());
  $("form-tasarim").addEventListener("submit", submitDesign);
  $("btn-tasarim-varsayilan").addEventListener("click", fillDesignDefaults);
  $("form-tur2").addEventListener("submit", submitRound2);
  $("r2-strateji").addEventListener("change", updateRound2Strategy);
  $("r2-deneysel").addEventListener("change", updateRound2Strategy);
  loadCapabilities();
  $("is-secici").addEventListener("change", (event) => setJob(event.target.value));
  showTab(location.hash.slice(1) || "girdi");
  const remembered = recalledJob();
  await loadJobList(remembered);
  const select = $("is-secici");
  if (!select.value && select.options.length > 1) select.value = select.options[1].value;   // en yeni iş
  if (select.value) await setJob(select.value);
  else renderJob(null);
}

document.addEventListener("DOMContentLoaded", init);
