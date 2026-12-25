import sys, re, csv, openpyxl, collections

SRC, OUT = sys.argv[1], sys.argv[2]

ASSAYS = {
 16:("P. falciparum 3D7","asexual blood stage","this paper"),
 17:("P. falciparum 3D7","asexual blood stage","original PBox"),
 22:("P. falciparum","stage IV gametocyte","this paper"),
 23:("P. falciparum","stage V gametocyte","original PBox"),
 24:("P. falciparum","liver stage","original PBox"),
 25:("T. cruzi","intracellular amastigote","this paper"),
 26:("T. cruzi","intracellular amastigote","original PBox"),
 27:("T. b. brucei","bloodstream form","this paper"),
 28:("T. b. brucei","bloodstream form","original PBox"),
 29:("T. b. rhodesiense","bloodstream form","original PBox"),
 30:("L. donovani","intracellular","this paper"),
 31:("L. major","intracellular","original PBox"),
 32:("L. infantum","macrophage","original PBox"),
 33:("L. donovani","axenic","original PBox"),
 34:("L. donovani","macrophage","original PBox"),
}
TOX = {36:("HEK293","this paper","flag"),37:("HEK293","this paper","IC50"),
       38:("HepG2","original PBox","CC50"),39:("HepG2","original PBox","CC20"),
       35:("infected PMM","original PBox","IC50")}

def parse(v):
    """return (value, censor, note). censor: '', '>', '<'. value None if unusable."""
    if v is None: return (None,"","empty")
    if isinstance(v,(int,float)): return (float(v),"","")
    s = str(v).strip()
    if s == "": return (None,"","empty")
    up = s.upper()
    if up in ("NT","N/A","NA"): return (None,"","not tested")
    if up == "IA": return (None,"","inactive (no value)")
    if up == "KTBA": return (None,"","known to be active, no value")
    s2 = re.sub(r"\(\d{4} data\)","",s).replace("µM","").replace("uM","").strip()
    s2 = re.sub(r"\*+$","",s2).strip()
    m = re.match(r"^([<>])\s*=?\s*([0-9.]+)\s*(nM|NM)?$", s2)
    if m:
        val = float(m.group(2))
        if m.group(3): val = val/1000.0
        return (val, m.group(1), "censored")
    m = re.match(r"^([0-9.]+)\s*(nM|NM)?$", s2)
    if m:
        val = float(m.group(1))
        if m.group(2): val = val/1000.0
        return (val,"","")
    return (None,"","unparsed: %s" % s)

wb = openpyxl.load_workbook(SRC, read_only=True, data_only=True)
rows = list(wb['Heatmap'].iter_rows(min_row=3, values_only=True))
out = []
unparsed = collections.Counter()
for r in rows:
    cid = r[12]
    if cid is None: continue
    cid = str(cid).strip()
    base = dict(compound_id=cid, chembl_id=(r[10] or ""), disease_set=(str(r[14]).strip() if r[14] else ""),
                clogp=r[8], mw_parent=r[5])
    for col,(org,stage,src) in ASSAYS.items():
        val,cen,note = parse(r[col-1])
        if note.startswith("unparsed"): unparsed[note]+=1
        out.append(dict(base, measurement="potency", organism=org, stage=stage, data_source=src,
                        value_uM=val, censor=cen, note=note))
    for col,(cell,src,kind) in TOX.items():
        val,cen,note = parse(r[col-1])
        if note.startswith("unparsed"): unparsed[note]+=1
        out.append(dict(base, measurement="toxicity_"+kind, organism=cell, stage="", data_source=src,
                        value_uM=val, censor=cen, note=note))

cols = ["compound_id","chembl_id","disease_set","clogp","mw_parent","measurement","organism","stage","data_source","value_uM","censor","note"]
with open(OUT,"w",newline="") as f:
    w = csv.DictWriter(f, fieldnames=cols); w.writeheader(); w.writerows(out)

print("compounds:", len({o['compound_id'] for o in out}))
print("tidy rows:", len(out))
usable = [o for o in out if o['value_uM'] is not None]
print("rows with a number:", len(usable), " of which censored:", sum(1 for o in usable if o['censor']))
print("\nwhy a cell has no number:")
for k,v in collections.Counter(o['note'] for o in out if o['value_uM'] is None).most_common():
    print("  %-30s %s" % (k,v))
if unparsed: print("\nUNPARSED:", unparsed.most_common())
