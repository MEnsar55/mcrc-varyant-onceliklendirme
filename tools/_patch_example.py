import pathlib
p = pathlib.Path(r"D:\ISEF2\mcrc_tool\mcrc_tool\cli.py"); t = p.read_text(encoding="utf-8")
old = '"site": {"active": [], "binding": []}, "target": "activity", "k": 2,'
new = '"site": {"active": [579, 719, 731, 734, 737, 741, 773, 779], "binding": []}, "target": "activity", "k": 2,'
assert old in t
t = t.replace(old, new)
t = t.replace('"_karar_bekleyen": [', '"_kaynak_site": "katalitik kalıntılar: bağımsız doğrulanmış yapısal tanım (mcrc_scale/data/mcrc/struct/mcrc_site_definition_verified.json; G579, S719, Y731, R734, Y737, K741, R773, E779); UniProt A9WIU3 aktif bölge açıklaması içermez",\n    "_karar_bekleyen": [')
p.write_text(t, encoding="utf-8"); print("ok")
