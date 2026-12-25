import csv, sys, collections

rows = list(csv.DictReader(open(sys.argv[1])))
OUT = sys.argv[2]

# --- potency: keep censoring information -------------------------------------
pot = collections.defaultdict(dict)   # compound -> organism -> (value, censor)
for r in rows:
    if r['measurement'] != 'potency' or not r['value_uM']:
        continue
    c, org, v, cen = r['compound_id'], r['organism'], float(r['value_uM']), r['censor']
    # keep the most potent (lowest) credible IC50 per organism; prefer uncensored
    cur = pot[c].get(org)
    key = (cen == '>', v)            # uncensored sorts first, then lower value
    if cur is None or key < (cur[1] == '>', cur[0]):
        pot[c][org] = (v, cen)

# --- cytotoxicity -------------------------------------------------------------
tox = {}
for r in rows:
    if r['organism'] == 'HepG2' and r['measurement'] == 'toxicity_CC50' and r['value_uM']:
        tox[r['compound_id']] = (float(r['value_uM']), r['censor'])

meta = {r['compound_id']: (r['chembl_id'], r['disease_set']) for r in rows}

out = []
for c, orgs in pot.items():
    if c not in tox:
        continue
    cc, cc_cen = tox[c]
    for org, (ic, ic_cen) in orgs.items():
        if ic_cen == '>':
            continue                 # inactive against this organism: SI not meaningful
        si = cc / ic
        if cc_cen == '>':
            kind, shown = 'lower bound', '>%.0f' % si
        elif cc_cen == '<':
            kind, shown = 'upper bound', '<%.0f' % si
        else:
            kind, shown = 'exact', '%.0f' % si
        ch, ds = meta[c]
        out.append(dict(compound_id=c, chembl_id=ch, disease_set=ds, organism=org,
                        ic50_uM='%.4g' % ic, cc50_uM='%s%.4g' % (cc_cen, cc),
                        selectivity_index=shown, si_numeric='%.1f' % si, si_type=kind))

out.sort(key=lambda d: -float(d['si_numeric']))
with open(OUT, 'w', newline='') as f:
    w = csv.DictWriter(f, fieldnames=list(out[0].keys())); w.writeheader(); w.writerows(out)

print("compound x organism pairs with a selectivity index:", len(out))
print("  exact:      ", sum(1 for d in out if d['si_type'] == 'exact'))
print("  lower bound:", sum(1 for d in out if d['si_type'] == 'lower bound'))
print("distinct compounds:", len({d['compound_id'] for d in out}))

print("\nIf you keep only exact values you would rank these as the best:")
for d in [d for d in out if d['si_type'] == 'exact'][:5]:
    print("  %-10s %-26s SI %-6s" % (d['compound_id'], d['organism'], d['selectivity_index']))
print("\nCompounds that an exact-values-only filter would hide, by SI lower bound:")
for d in [d for d in out if d['si_type'] == 'lower bound'][:5]:
    print("  %-10s %-26s SI %-6s (%s)" % (d['compound_id'], d['organism'], d['selectivity_index'], d['disease_set']))
