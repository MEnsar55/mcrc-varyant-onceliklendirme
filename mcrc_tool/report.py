"""Rapor üretimi: report.md ve report.html (çevrimdışı, kendi içinde). PDF isteğe bağlı (mdkit varsa)."""
import os, json, html, re
import pandas as pd

BANNER = "Bu skor aktivite artışını garanti etmez; ilk tur ölçümüyle sınanmalıdır."
LEVEL_TR = {"info": "Bilgi", "warn": "Uyarı", "critical": "Kritik"}


def _table(df, cols, header=None):
    header = header or cols
    lines = ["| " + " | ".join(header) + " |", "|" + "|".join("---" for _ in cols) + "|"]
    for _, r in df.iterrows(): lines.append("| " + " | ".join(str(r[c]) for c in cols) + " |")
    return "\n".join(lines)


def build_markdown(job_dir):
    job = json.load(open(os.path.join(job_dir, "job.json"), encoding="utf-8"))
    sel = pd.read_csv(os.path.join(job_dir, "selection.csv")); warns = json.load(open(os.path.join(job_dir, "warnings.json"), encoding="utf-8"))
    meta = json.load(open(os.path.join(job_dir, "meta.json"), encoding="utf-8")) if os.path.exists(os.path.join(job_dir, "meta.json")) else {}
    seal = json.load(open(os.path.join(job_dir, "SEAL.json"), encoding="utf-8")) if os.path.exists(os.path.join(job_dir, "SEAL.json")) else None
    mock = "SAHTE VERİ" in json.dumps(job, ensure_ascii=False)
    L = [f"# {job.get('name', 'İş')} — varyant önceliklendirme raporu", "", f"> {BANNER}", ""]
    if mock: L += ["> **SAHTE VERİ (mock):** bu rapor gerçek sonuç değildir.", ""]
    L += ["## Girdi", "", f"- UniProt: {job.get('uniprot') or '-'}; bölge: {meta.get('region', job.get('region'))}; yapı: {meta.get('structure_source', '-')}",
          f"- Hedef özellik: {job.get('target')}; kollar: {json.dumps(job.get('arms', {}), ensure_ascii=False)}; güvenlik süzgeci (Å): {job.get('safety_filter_angstrom')}",
          f"- Varyant sayısı: {meta.get('n_variants', '-')}; aktif/bağlanma kalıntı sayısı: {meta.get('n_site_residues', '-')}", "", "## Uyarılar", ""]
    for w in warns: L.append(f"- **{LEVEL_TR.get(w['level'], w['level'])} · {w['code']}:** {w['message']}")
    L += ["", "## Seçilen liste (ilk tur)", "", _table(sel, ["arm", "order", "variant", "position", "rank_in_arm", "reason"], ["Kol", "Sıra", "Varyant", "Konum", "Kol sırası", "Gerekçe"]), "",
          "## Yöntem özeti", "", "- Hazır skor: SaProt, ESM-2 (650M) ve ESM-1v (tek model) log-olabilirlik oranlarının panel içi sıra toplamı.",
          "- Kararlılık kolu: yalnız ProteinGym kararlılık deneyleriyle eğitilmiş model (protokol v6.1).",
          "- Mekanizma özellikleri (protokol v6.0): aktif/bağlanma bölgesi uzaklığı, çözücüye açıklık, yük değişimi, perdelenmiş Coulomb.",
          "- Ölçüt: laboratuvar sorusundan türetilmiş 'ilk k içinde WT'den iyi en az bir varyant'; ayrıntı: ölçek çalışması protokolleri.", ""]
    if (meta.get("mpnn") or {}).get("status") == "ok":
        L += ["## Ek kanıt (ZS4)", "", "- variants.csv'deki `mpnn_llr`, `zs4_score`, `zs4_rank` sütunları ProteinMPNN (resmi kod, v_48_020) ile üretildi: ek kanıt; yapı tabanlı, kararlılık ağırlıklı, aktivitede kanıtlanmadı.",
              "- Seçim ve varsayılan sıralama hazır skordur; bu sütunlar seçimi değiştirmedi.", ""]
    if seal:
        L += ["## Mühür", "", f"- Zaman: {seal['sealed_at']}; araç sürümü: {seal['tool_version']}", f"- İş özeti (SHA-256): `{seal['job_sha256']}`", f"- Kod özeti (SHA-256): `{seal['code_sha256']}`", ""]
    else:
        L += ["## Mühür", "", "Bu iş henüz mühürlenmedi. Ölçümden önce mühürleyin.", ""]
    return "\n".join(L)


def _inline(s):
    s = html.escape(s); s = re.sub(r"\*\*(.+?)\*\*", r"<b>\1</b>", s); s = re.sub(r"`(.+?)`", r"<code>\1</code>", s); return s


def md_to_html(md):
    out, in_ul, in_tb = ["<!doctype html><meta charset='utf-8'><title>Rapor</title><style>body{font-family:system-ui,Segoe UI,Arial;max-width:900px;margin:24px auto;padding:0 16px;line-height:1.5;color:#1c2530}"
                         "table{border-collapse:collapse;width:100%}td,th{border:1px solid #c9d1da;padding:4px 8px;font-size:14px}th{background:#eef2f7}blockquote{background:#fff7e0;border-left:4px solid #e0a800;margin:12px 0;padding:8px 12px}code{background:#eef2f7;padding:1px 4px}</style>"], False, False
    for ln in md.splitlines():
        if ln.startswith("|"):
            cells = [c.strip() for c in ln.strip().strip("|").split("|")]
            if set("".join(cells)) <= set("-: "): continue
            if not in_tb: out.append("<table>"); in_tb = True; out.append("<tr>" + "".join(f"<th>{_inline(c)}</th>" for c in cells) + "</tr>"); continue
            out.append("<tr>" + "".join(f"<td>{_inline(c)}</td>" for c in cells) + "</tr>"); continue
        if in_tb: out.append("</table>"); in_tb = False
        if ln.startswith("- "):
            if not in_ul: out.append("<ul>"); in_ul = True
            out.append(f"<li>{_inline(ln[2:])}</li>"); continue
        if in_ul: out.append("</ul>"); in_ul = False
        if ln.startswith("# "): out.append(f"<h1>{_inline(ln[2:])}</h1>")
        elif ln.startswith("## "): out.append(f"<h2>{_inline(ln[3:])}</h2>")
        elif ln.startswith("> "): out.append(f"<blockquote>{_inline(ln[2:])}</blockquote>")
        elif ln.strip(): out.append(f"<p>{_inline(ln)}</p>")
    if in_tb: out.append("</table>")
    if in_ul: out.append("</ul>")
    return "\n".join(out)


def write_reports(job_dir):
    md = build_markdown(job_dir)
    open(os.path.join(job_dir, "report.md"), "w", encoding="utf-8").write(md)
    open(os.path.join(job_dir, "report.html"), "w", encoding="utf-8").write(md_to_html(md))
