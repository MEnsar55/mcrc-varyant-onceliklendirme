"""Numaralandırma kapısı (v0.2.1): varyant adındaki WT harfi, dizideki o konumun harfiyle uyuşmalı.

Neden: farklı kayıtlar farklı numaralandırma kullanır (ör. A9WIU3 ve Q6QQP7: 384 sonrası +1 kayma). Kontrol/dışlama/ölçüm adları
yanlış numaralandırmayla yazılırsa sessizce başka bir kalıntıya ya da hiçbir varyanta denk gelir. Burada uyuşmazlık HATA olur
(NumberingError, kod NUMARALANDIRMA_UYUSMAZLIGI); adların tamamı tek tutarlı kaymayla çözülüyorsa ileti kaymayı söyler.

Ad biçimi: <WT><konum><MT> (ör. N940V). 'WT', 'EV', 'POS1' gibi varyant olmayan adlar atlanır. Haritada olmayan konumlar
"doğrulanamayan" olarak raporlanır (hata değildir).
"""
import re

from . import definitions as D

CODE = "NUMARALANDIRMA_UYUSMAZLIGI"
NAME_RE = re.compile(rf"^([{D.AA}])(\d+)([{D.AA}])$")
SHIFTS = (1, -1, 2, -2, 3, -3)          # denenen numaralandırma kaymaları (ad numarası - dizi numarası)
SINGLE_NAME_SHIFTS = (1, -1)            # tek uyuşmazlıkta şans eşleşmesi kolay: yalnız bilinen ±1 kayması denenir (A9WIU3/Q6QQP7)


class NumberingError(ValueError):
    """WT harfi uyuşmazlığı. code: API kısa kodu; mismatches: [{name, wt, pos, expected}]; shift: tutarlı kayma (yoksa None)."""

    def __init__(self, message, mismatches=(), shift=None, code=CODE):
        super().__init__(message)
        self.code = code
        self.mismatches = list(mismatches)
        self.shift = shift


def parse_name(name):
    """'N940V' -> ('N', 940, 'V'); varyant biçiminde değilse None."""
    m = NAME_RE.match(str(name).strip().upper())
    return (m.group(1), int(m.group(2)), m.group(3)) if m else None


def wt_map_from_sequence(seq, offset=1):
    """Dizi -> {konum: {WT harfi}} (ilk kalıntı `offset`, varsayılan 1)."""
    return {i + offset: {c} for i, c in enumerate(str(seq).strip().upper())}


def wt_map_from_table(table):
    """Varyant tablosu -> {konum: {WT harfleri}}. 'wt' ve konum sütunu ('position' ya da 'pos_full') varsa onlardan, yoksa adlardan."""
    out = {}
    cols = set(table.columns)
    pos_col = "position" if "position" in cols else ("pos_full" if "pos_full" in cols else None)
    if "wt" in cols and pos_col:
        for p, w in zip(table[pos_col], table["wt"]):
            try:
                out.setdefault(int(p), set()).add(str(w).strip().upper())
            except (TypeError, ValueError):
                continue
        return out
    for v in table["variant"]:
        parsed = parse_name(v)
        if parsed:
            out.setdefault(parsed[1], set()).add(parsed[0])
    return out


def _find_shift(mismatches, wt_map):
    """Tüm uyuşmazlıkları çözen ilk kayma (ad numarası = dizi numarası + kayma); yoksa None.
    En az 2 uyuşmazlık: ±1..±3; tek uyuşmazlık: yalnız ±1 (tek adın şans eşleşmesi kolaydır; ipucu yalnız ipucudur)."""
    if not mismatches:
        return None
    for k in (SHIFTS if len(mismatches) >= 2 else SINGLE_NAME_SHIFTS):
        if all(m["wt"] in wt_map.get(m["pos"] - k, ()) for m in mismatches):
            return k
    return None


def check_names(names, wt_map, context="ad", raise_error=True):
    """Adların WT harflerini haritaya karşı denetler.
    Dönüş: dict(n_checked, mismatches, unverifiable, shift). Uyuşmazlık varsa ve raise_error ise NumberingError fırlatır."""
    mismatches, unverifiable, n_checked, seen = [], [], 0, set()
    for name in names:
        parsed = parse_name(name)
        if parsed is None:
            continue
        key = str(name).strip().upper()
        if key in seen:
            continue
        seen.add(key)
        wt, pos, _ = parsed
        expected = wt_map.get(pos)
        if not expected:
            unverifiable.append(str(name).strip())
            continue
        n_checked += 1
        if wt not in expected:
            mismatches.append(dict(name=str(name).strip(), wt=wt, pos=pos, expected="/".join(sorted(expected))))
    shift = _find_shift(mismatches, wt_map)
    result = dict(n_checked=n_checked, mismatches=mismatches, unverifiable=unverifiable, shift=shift)
    if mismatches and raise_error:
        raise NumberingError(_message(context, mismatches, shift), mismatches, shift)
    return result


def _message(context, mismatches, shift):
    shown = "; ".join(f"{m['name']} (dizide {m['pos']}. konum {m['expected']}, ad {m['wt']} diyor)" for m in mismatches[:8])
    more = f" ... (+{len(mismatches) - 8})" if len(mismatches) > 8 else ""
    hint = ""
    if shift is not None:
        hint = (f" Tüm uyuşmazlıklar {shift:+d} kaymasıyla çözülüyor: adlar dizi numaralandırmasına göre {shift:+d} kaymış görünüyor "
                "(farklı UniProt kaydının numarası kullanılmış olabilir; ör. A9WIU3 ile Q6QQP7 arasında 384 sonrası +1).")
    return (f"Numaralandırma uyuşmazlığı ({context}): {len(mismatches)} ad dizideki WT harfiyle uyuşmuyor: {shown}{more}.{hint} "
            "Adları, işin dizisinin numaralandırmasıyla yeniden yazın.")


def check_spec_names(spec, seq):
    """İş tanımındaki kontrol (pos/neg) ve dışlama (exclude_variants) adlarını dizi numaralandırmasına karşı denetler; uyuşmazlıkta NumberingError."""
    wt_map = wt_map_from_sequence(seq)
    groups = []
    ctl = (spec or {}).get("controls") or {}
    for kind in ("pos", "neg"):
        groups.append((f"controls.{kind}", ctl.get(kind) or []))
    groups.append(("exclude_variants", (spec or {}).get("exclude_variants") or []))
    errors, shifts = [], set()
    for ctx, names in groups:
        r = check_names(names, wt_map, context=ctx, raise_error=False)
        if r["mismatches"]:
            errors.append((ctx, r))
            shifts.add(r["shift"])
    if errors:
        allm = [m for _, r in errors for m in r["mismatches"]]
        shift = shifts.pop() if len(shifts) == 1 else None
        ctxs = ", ".join(c for c, _ in errors)
        raise NumberingError(_message(ctxs, allm, shift), allm, shift)
