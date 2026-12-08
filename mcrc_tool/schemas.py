"""REST uçlarının girdi/çıktı şemaları (JSON Schema alt kümesi) ve küçük bir doğrulayıcı (bağımlılık yok).

GET /api/schema bu sözlüğü döndürür; testler her ucun gerçek yanıtını bu şemalarla doğrular.
Desteklenen anahtar sözcükler: type (tek veya liste), required, properties, items, enum, minimum, maximum, additionalProperties (bool).
Şemalar KASITLI olarak gevşektir: yalnız arayüzün dayandığı alanları ve türleri sabitler; fazladan alan serbesttir.
"""

_TYPES = {"string": str, "boolean": bool, "array": (list, tuple), "object": dict, "null": type(None)}


def _is_type(value, t):
    if t == "number":
        return isinstance(value, (int, float)) and not isinstance(value, bool)
    if t == "integer":
        return isinstance(value, int) and not isinstance(value, bool)
    return isinstance(value, _TYPES[t])


def validate(instance, schema, path="$"):
    """Şemaya uymayan her yer için bir metin içeren liste döndürür (boş liste = geçerli)."""
    errors = []
    t = schema.get("type")
    if t is not None:
        ts = t if isinstance(t, list) else [t]
        if not any(_is_type(instance, x) for x in ts):
            return [f"{path}: tür {ts} bekleniyordu, gelen {type(instance).__name__}"]
    if "enum" in schema and instance not in schema["enum"]:
        errors.append(f"{path}: {instance!r} değeri {schema['enum']} içinde değil")
    if isinstance(instance, (int, float)) and not isinstance(instance, bool):
        if "minimum" in schema and instance < schema["minimum"]:
            errors.append(f"{path}: {instance} < {schema['minimum']}")
        if "maximum" in schema and instance > schema["maximum"]:
            errors.append(f"{path}: {instance} > {schema['maximum']}")
    if isinstance(instance, dict):
        for k in schema.get("required", []):
            if k not in instance:
                errors.append(f"{path}: zorunlu alan yok: {k}")
        props = schema.get("properties", {})
        for k, sub in props.items():
            if k in instance:
                errors += validate(instance[k], sub, f"{path}.{k}")
        if schema.get("additionalProperties") is False:
            for k in instance:
                if k not in props:
                    errors.append(f"{path}: beklenmeyen alan: {k}")
    if isinstance(instance, (list, tuple)) and "items" in schema:
        for i, item in enumerate(instance):
            errors += validate(item, schema["items"], f"{path}[{i}]")
    return errors


STR, NUM, INT, BOOL, ARR, OBJ = {"type": "string"}, {"type": "number"}, {"type": "integer"}, {"type": "boolean"}, {"type": "array"}, {"type": "object"}
NUM_OR_NULL = {"type": ["number", "null"]}
STR_OR_NULL = {"type": ["string", "null"]}

ERROR = {"type": "object", "required": ["error", "code"], "properties": {"error": STR, "code": STR}}
WARNING = {"type": "object", "required": ["code", "level", "message"],
           "properties": {"code": STR, "level": {"type": "string", "enum": ["info", "warn", "critical"]}, "message": STR}}
STATUS = {"type": "object", "required": ["state", "progress", "message"],
          "properties": {"state": {"type": "string", "enum": ["queued", "running", "done", "error"]}, "progress": NUM, "message": STR}}

JOB_SPEC = {"type": "object", "properties": {
    "name": STR, "sequence": STR_OR_NULL, "uniprot": STR_OR_NULL, "region": {"type": ["array", "null"]}, "structure": OBJ, "site": OBJ,
    "target": {"type": "string", "enum": ["activity", "stability"]}, "k": INT, "arms": OBJ, "exclude_positions": ARR, "exclude_variants": ARR,
    "safety_filter_angstrom": NUM_OR_NULL, "controls": OBJ, "evidence": {"type": "object", "properties": {"mpnn": BOOL}}, "seed": INT}}

VARIANT_ROW = {"type": "object", "required": ["variant", "selected_arms"], "properties": {"variant": STR, "selected_arms": ARR}}
SELECTION_ROW = {"type": "object", "required": ["arm", "variant"], "properties": {"arm": STR, "variant": STR}}

DESIGN_INPUT = {"type": "object", "properties": {
    "n1": INT, "n2": INT, "p1": NUM, "p2": NUM, "alpha": NUM, "alternative": {"type": "string", "enum": ["greater", "two-sided"]},
    "target_power": NUM, "n_max": INT, "n_select": INT, "p_good": ARR, "target_prob": NUM}, "additionalProperties": False}
DESIGN_RESULT = {"type": "object", "required": ["inputs", "defaults_used", "at_least_one", "power", "required_n", "warnings"], "properties": {
    "inputs": OBJ, "defaults_used": ARR,
    "at_least_one": {"type": "object", "required": ["n", "rows"], "properties": {"n": INT, "rows": {"type": "array", "items": {
        "type": "object", "required": ["p", "prob"], "properties": {"p": NUM, "prob": {"type": "number", "minimum": 0, "maximum": 1}}}}}},
    "power": {"type": "object", "required": ["power", "n1", "n2", "comparable"], "properties": {
        "power": {"type": "number", "minimum": 0, "maximum": 1}, "n1": INT, "n2": INT, "comparable": BOOL}},
    "required_n": {"type": "object", "required": ["reached"], "properties": {"reached": BOOL, "n1": {"type": ["integer", "null"]}, "n2": {"type": ["integer", "null"]}}},
    "min_detectable_p1": OBJ, "warnings": {"type": "array", "items": WARNING}, "note": STR}}

ROUND2_INPUT = {"type": "object", "properties": {
    "strategy": {"type": "string", "enum": ["static", "hot", "gpucb"]}, "n": INT, "max_per_position": {"type": ["integer", "null"]}, "experimental": BOOL,
    "exclude_positions": ARR, "exclude_variants": ARR, "exclude_low_plddt": BOOL, "seed": INT}, "additionalProperties": False}
ROUND2_RESULT = {"type": "object", "required": ["strategy", "experimental", "rows", "warnings", "excluded", "list_sha256"], "properties": {
    "strategy": {"type": "string", "enum": ["static", "hot", "gpucb"]}, "experimental": BOOL, "excluded": OBJ, "list_sha256": STR, "gpucb": OBJ,
    "rows": {"type": "array", "items": {"type": "object", "required": ["order", "variant", "position"], "properties": {"order": INT, "variant": STR, "position": INT}}},
    "warnings": {"type": "array", "items": WARNING}}}

COMPARISON = {"type": "object", "required": ["interpret_blocked", "arms", "n_measured"], "properties": {
    "interpret_blocked": BOOL, "arms": OBJ, "n_measured": INT, "warnings": ARR}}

ENDPOINTS = {
    "POST /api/jobs": {"request": JOB_SPEC, "response": {"type": "object", "required": ["job_id"], "properties": {"job_id": STR}}, "status": 201},
    "GET /api/jobs": {"response": {"type": "object", "required": ["jobs"], "properties": {"jobs": {"type": "array", "items": {
        "type": "object", "required": ["job_id", "name", "state", "sealed"], "properties": {"job_id": STR, "name": STR, "state": STR, "sealed": BOOL, "mock": BOOL}}}}}, "status": 200},
    "GET /api/jobs/<id>": {"response": {"type": "object", "required": ["job_id", "status", "job", "warnings", "summary", "sealed"], "properties": {
        "job_id": STR, "status": STATUS, "job": OBJ, "warnings": {"type": "array", "items": WARNING}, "summary": OBJ, "sealed": BOOL, "mock": BOOL}}, "status": 200},
    "GET /api/jobs/<id>/variants": {"response": {"type": "object", "required": ["total", "total_all", "limit", "offset", "columns", "rows"], "properties": {
        "total": INT, "total_all": INT, "limit": INT, "offset": INT, "columns": ARR, "rows": {"type": "array", "items": VARIANT_ROW}}}, "status": 200},
    "GET /api/jobs/<id>/selection": {"response": {"type": "object", "required": ["columns", "rows", "total"], "properties": {
        "columns": ARR, "total": INT, "rows": {"type": "array", "items": SELECTION_ROW}}}, "status": 200},
    "POST /api/jobs/<id>/seal": {"response": {"type": "object", "required": ["sealed_at", "files", "job_sha256"], "properties": {"sealed_at": STR, "files": OBJ, "job_sha256": STR}}, "status": 200},
    "GET /api/jobs/<id>/report.<md|html|pdf>": {"response": {"type": "string"}, "status": 200, "content_type": "text/markdown | text/html | application/pdf"},
    "POST /api/jobs/<id>/measurements": {"request": {"type": "multipart/json", "note": "multipart 'file' (.csv) + 'threshold' + 'include_evidence', veya JSON {rows: [...], threshold, include_evidence}"},
                                        "response": {"type": "object", "required": ["ok", "n_rows", "sealed", "comparison"], "properties": {"ok": BOOL, "n_rows": INT, "sealed": BOOL, "comparison": COMPARISON}}, "status": 200},
    "GET /api/jobs/<id>/comparison": {"response": COMPARISON, "status": 200},
    "GET /api/jobs/<id>/download/<name>": {"response": {"type": "file"}, "status": 200},
    "POST /api/plate/analyze": {"request": {"type": "multipart", "note": "'file' (.csv/.xlsx) + isteğe bağlı wt, empty, window_start, window_end, path_cm, min_r2, n_boot, seed"},
                                "response": {"type": "object", "required": ["rows", "n"], "properties": {"rows": ARR, "n": INT}}, "status": 200},
    "GET /api/capabilities": {"response": {"type": "object", "required": ["version", "mock", "evidence", "round2", "design"], "properties": {
        "version": STR, "mock": BOOL, "evidence": {"type": "object", "required": ["mpnn"], "properties": {"mpnn": {"type": "object", "required": ["available", "reason", "label"],
            "properties": {"available": BOOL, "reason": STR, "label": STR}}}},
        "round2": OBJ, "design": OBJ}}, "status": 200},
    "GET /api/design/defaults": {"response": {"type": "object", "required": ["defaults", "warning_text"], "properties": {"defaults": OBJ, "warning_text": STR}}, "status": 200},
    "POST /api/design/calc": {"request": DESIGN_INPUT, "response": DESIGN_RESULT, "status": 200},
    "POST /api/jobs/<id>/round2": {"request": ROUND2_INPUT, "response": ROUND2_RESULT, "status": 200},
    "GET /api/jobs/<id>/round2": {"response": ROUND2_RESULT, "status": 200},
    "GET /api/schema": {"response": {"type": "object", "required": ["endpoints", "error"], "properties": {"endpoints": OBJ, "error": OBJ}}, "status": 200},
    "ERROR": {"response": ERROR, "status": "4xx/5xx"},
}
