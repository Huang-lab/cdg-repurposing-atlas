# Pre-registered layout reconstruction of PXD050018 (PROTOCOL_PASS3.md v1.0 sections 3 to 5, addendum v1.1 section A).
# Reads data/prepared.csv.gz (written by code/prepare_data.py) and the frozen documented values; writes
# results/layout_candidates.csv, results/layout_acceptance.json and results/layout_details/*.
# Usage: python -I code/layout.py <glm101_pass3 dir> [--quick]   (--quick only for tests: fewer resamples)
import itertools, json, sys, time
from pathlib import Path
import numpy as np
import pandas as pd

G = Path(sys.argv[1]).resolve()
QUICK = "--quick" in sys.argv
SEED = 20261119
B_PAIR = 1000 if not QUICK else 50
B_NULL = 2000 if not QUICK else 50
B_BOOT = 1000 if not QUICK else 50
CH = ["126", "127N", "127C", "128N", "128C", "129N", "129C", "130N", "130C", "131N", "131C", "132N", "132C", "133N", "133C", "134N"]
DIS = ["PMM2", "ALG2", "ALG11"]
K = {"PMM2": 3, "ALG2": 3, "ALG11": 2}
CORE = ["HMGCR", "LDLR", "FDFT1", "SQLE"]
PRIORITY = ["exact", "volcano", "up_gt2fold", "down", "up", "unchanged"]
OUT = G / "results"; DET = OUT / "layout_details"; DET.mkdir(parents=True, exist_ok=True)
t0 = time.time()

# ------------------------------------------------------------------ data (protocol section 3)
prep = pd.read_csv(G / "data/prepared.csv.gz")
L = np.log2(prep[CH].to_numpy(float))
ok = np.isfinite(L).all(1)
prep, L = prep[ok].reset_index(drop=True), L[ok]
chan_med = np.median(L, 0)
X = L - chan_med                       # per-channel median centring
genes = prep["symbol"].tolist()
gidx = {g: i for i, g in enumerate(genes)}
n_prot = len(genes)
print(f"prepared proteins (complete over 16 channels): {n_prot}")

# ------------------------------------------------------------------ documented values
doc = pd.read_csv(G / "notes/documented_values.csv")
split = dict(pd.read_csv(G / "notes/holdout_split.csv")[["gene", "set"]].values)
heat = pd.read_csv(G / "notes/heatmap_values.csv")
HCOLS = {d: ([f"P{k}_T" for k in range(1, K[d] + 1)] + [f"P{k}_U" for k in range(1, K[d] + 1)]) for d in DIS}

def numeric_items(which):
    """One item per (disease, gene) by priority, genes of the given set only, quantified genes only."""
    rows = doc[(doc["kind"] != "heatmap") & (doc["gene"].map(split) == which)].copy()
    rows["pr"] = rows["kind"].map(PRIORITY.index)
    rows = rows.sort_values("pr").drop_duplicates(["disease", "gene"])
    rows["quantified"] = rows["gene"].isin(gidx)
    return rows

def heat_matrix(d, which):
    h = heat[(heat["disease"] == d) & (heat["protein"].map(split) == which)]
    m = h.pivot(index="protein", columns="column", values="value_0min_1max")[HCOLS[d]]
    m = m.loc[[g for g in h["protein"].unique() if g in gidx]]
    return m

def rowstd(a):
    a = a - a.mean(-1, keepdims=True)
    s = a.std(-1, keepdims=True)
    s[s == 0] = np.nan
    return a / s

def loss(kind, v, lfc):
    if kind in ("exact", "volcano"): l = np.abs(lfc - v)
    elif kind == "up_gt2fold": l = np.maximum(0, 1.0 - lfc)
    elif kind == "down": l = np.maximum(0, lfc)
    elif kind == "up": l = np.maximum(0, -lfc)
    elif kind == "unchanged": l = np.maximum(0, np.abs(lfc) - 0.58)
    return np.minimum(l, 1.0)

# ------------------------------------------------------------------ step A: pairing (protocol 4.1)
def all_matchings(n):
    out = []
    def rec(rem, cur):
        if not rem:
            out.append(cur[:]); return
        a = rem[0]
        for j in range(1, len(rem)):
            b = rem[j]
            cur.append((a, b)); rec(rem[1:j] + rem[j + 1:], cur); cur.pop()
    rec(list(range(n)), [])
    return np.array(out, dtype=np.int8)

MATCH = all_matchings(16)              # (2027025, 8, 2)
assert MATCH.shape[0] == 2027025

def corr_channels(Xs):
    Z = Xs - Xs.mean(1, keepdims=True)
    return np.corrcoef(Z.T)

def best_matchings(R):
    s = R[MATCH[:, :, 0], MATCH[:, :, 1]].sum(1)
    o = np.argsort(-s)[:2]
    return o[0], s[o[0]], o[1], s[o[1]]

R = corr_channels(X)
bi, bs, si, ss = best_matchings(R)
Mstar = [tuple(sorted(map(int, p))) for p in MATCH[bi]]
Mstar.sort()
partner = {}
for a, b in Mstar: partner[a] = b; partner[b] = a
A1 = all(int(np.argmax(np.where(np.arange(16) == c, -9, R[c]))) == partner[c] for c in range(16))
gaps = []
for c in range(16):
    others = [R[c, j] for j in range(16) if j not in (c, partner[c])]
    gaps.append(R[c, partner[c]] - max(others))
A2 = min(gaps) >= 0.05
rng = np.random.default_rng([SEED, 1])
same = 0
for b in range(B_PAIR):
    idx = rng.integers(0, n_prot, n_prot)
    bb = best_matchings(corr_channels(X[idx]))[0]
    same += int(bb == bi)
A3 = same >= 0.99 * B_PAIR
pairing_ok = bool(A1 and A2 and A3 and bs > ss)
fig1b_pairs = sorted([(0, 3), (1, 4), (2, 5), (6, 9), (7, 10), (8, 11), (12, 14), (13, 15)])
pairing = dict(pairs=[[CH[a], CH[b]] for a, b in Mstar], within_pair_r=[round(float(R[a, b]), 4) for a, b in Mstar],
               best_sum=float(bs), second_best_sum=float(ss), A1_reciprocal_best=bool(A1), A2_min_gap=round(float(min(gaps)), 4), A2=bool(A2),
               A3_bootstrap_same=f"{same}/{B_PAIR}", A3=bool(A3), accepted=pairing_ok,
               adjacent_channel_pairs=sum(b - a == 1 for a, b in Mstar), equals_figure1B_order_pairing=Mstar == fig1b_pairs)
print("pairing:", pairing)
pd.DataFrame(R, index=CH, columns=CH).round(4).to_csv(DET / "channel_correlation.csv")

P = len(Mstar)
Dp = np.stack([X[:, a] - X[:, b] for a, b in Mstar])     # (8, n_prot), orientation +1: first channel treated

# ------------------------------------------------------------------ scoring machinery (protocol 5.2)
SUBSETS = {d: list(itertools.combinations(range(P), K[d])) for d in DIS}
PERMS = {d: list(itertools.permutations(range(K[d]))) for d in DIS}

def make_spec(gmap, gene_weights=None, which="selection"):
    """gmap: documented gene -> protein row index (identity for real data, random for nulls).
    gene_weights: multiplicity per gene (bootstrap); None = 1 each."""
    w = gene_weights or {}
    items, heats = {}, {}
    num = numeric_items(which)
    n_total = 0
    for d in DIS:
        r = num[(num["disease"] == d) & num["gene"].isin(gmap)]
        lst = []
        for _, it in r.iterrows():
            m = w.get(it["gene"], 1)
            for _ in range(m):
                lst.append((gmap[it["gene"]], it["kind"], float(it["value"])))
        items[d] = lst; n_total += len(lst)
        hm = heat[(heat["disease"] == d) & (heat["protein"].map(split) == which)]
        hm = hm.pivot(index="protein", columns="column", values="value_0min_1max")[HCOLS[d]]
        rows, hv = [], []
        for g in hm.index:
            if g in gmap:
                for _ in range(w.get(g, 1)):
                    rows.append(gmap[g]); hv.append(hm.loc[g].to_numpy(float))
        heats[d] = (np.array(rows, int), rowstd(np.array(hv)) if hv else None)
    return items, heats, n_total

KIND_CODE = {k: i for i, k in enumerate(PRIORITY)}

def vloss(kc, v, lfc):
    """Vectorised item loss (protocol 5.2), capped at 1."""
    l = np.where(kc <= 1, np.abs(lfc - v),
        np.where(kc == 2, np.maximum(0, 1.0 - lfc),
        np.where(kc == 3, np.maximum(0, lfc),
        np.where(kc == 4, np.maximum(0, -lfc), np.maximum(0, np.abs(lfc) - 0.58)))))
    return np.minimum(l, 1.0)

def disease_tables(spec, Dp_, Xc):
    """For each disease: f[subset, orientation code] = r_d/3 - L_d/n_total with the best labelling (r_d maximised over labellings).
    Both matrices are row-standardised over the same 2k columns, so the flattened Pearson correlation equals the mean elementwise product
    (rows with a constant value are dropped); the row standardisation of the data does not depend on orientation or labelling."""
    items, heats, n_total = spec
    res = {}
    for d in DIS:
        k = K[d]; subs = SUBSETS[d]; n_or = 2 ** k
        f = np.zeros((len(subs), n_or)); lab = np.zeros((len(subs), n_or), int); rd = np.zeros((len(subs), n_or)); ld = np.zeros((len(subs), n_or))
        it = items[d]
        if it:
            irow = np.array([x[0] for x in it]); kc = np.array([KIND_CODE[x[1]] for x in it]); vals = np.array([x[2] for x in it])
        hrows, H = heats[d]
        okH = np.isfinite(H).all(1) if H is not None else None
        ors = [np.array([1 if (oc >> j) & 1 == 0 else -1 for j in range(k)]) for oc in range(n_or)]
        for si_, S in enumerate(subs):
            chans = [c for p in S for c in Mstar[p]]          # pair j -> columns 2j (first channel), 2j+1 (second)
            if H is not None and len(hrows):
                Dm = rowstd(Xc[np.ix_(hrows, chans)])
                okr = okH & np.isfinite(Dm).all(1)
                Dm, Hm = Dm[okr], H[okr]
            for oc in range(n_or):
                o = ors[oc]
                lsum = float(vloss(kc, vals, (o[:, None] * Dp_[list(S)][:, irow]).mean(0)).sum()) if it else 0.0
                best_r, best_l = 0.0, 0
                if H is not None and len(hrows):
                    tcol = [2 * j + (0 if o[j] == 1 else 1) for j in range(k)]
                    ucol = [2 * j + (1 if o[j] == 1 else 0) for j in range(k)]
                    best_r = -np.inf
                    for li, perm in enumerate(PERMS[d]):
                        cols = [tcol[perm[i]] for i in range(k)] + [ucol[perm[i]] for i in range(k)]
                        r = float((Dm[:, cols] * Hm).mean())
                        if r > best_r: best_r, best_l = r, li
                f[si_, oc] = best_r / 3 - lsum / max(n_total, 1)
                lab[si_, oc] = best_l; rd[si_, oc] = best_r; ld[si_, oc] = lsum
        res[d] = dict(f=f, lab=lab, r=rd, lsum=ld)
    return res

# enumerate partitions (PMM2 3, ALG2 3, ALG11 2)
PARTS = []
for a in itertools.combinations(range(P), 3):
    rest = [x for x in range(P) if x not in a]
    for b in itertools.combinations(rest, 3):
        c = tuple(x for x in rest if x not in b)
        PARTS.append((a, b, c))
assert len(PARTS) == 560
SUBIDX = {d: {S: i for i, S in enumerate(SUBSETS[d])} for d in DIS}

def full_table(tabs):
    """T for all 560 partitions x 256 orientation vectors."""
    T = np.zeros((560, 256))
    ov = np.array([[(v >> p) & 1 for p in range(P)] for v in range(256)])  # 0 -> +1, 1 -> -1 per pair
    for pi, part in enumerate(PARTS):
        tot = np.zeros(256)
        for d, S in zip(DIS, part):
            code = np.zeros(256, int)
            for j, p in enumerate(S):
                code |= ov[:, p] << j
            tot += tabs[d]["f"][SUBIDX[d][S], code]
        T[pi] = tot
    return T

def best_of(T):
    i = np.unravel_index(np.argmax(T), T.shape)
    return int(i[0]), int(i[1]), float(T[i])

def s_d(T):
    per_part = T.max(1)
    return float(per_part.max() - np.median(per_part)), per_part

ident = {g: gidx[g] for g in set(doc["gene"]) if g in gidx}
spec = make_spec(ident)
tabs = disease_tables(spec, Dp, X)
T = full_table(tabs)
bpi, bov, Tbest = best_of(T)
per_part = T.max(1)
order = np.argsort(-per_part)
second_part_T = float(per_part[order[1]])
SD_obs, _ = s_d(T)
o_best = np.array([1 if (bov >> p) & 1 == 0 else -1 for p in range(P)])
part_best = PARTS[bpi]
print(f"best layout T = {Tbest:.4f}; best other partition T = {second_part_T:.4f}; S_D = {SD_obs:.4f}; {time.time()-t0:.0f} s")

# orientation core (O2)
core_rows = [gidx[g] for g in CORE if g in gidx]
c_p = Dp[:, core_rows].mean(1)
core_agree = [(np.sign(Dp[p, core_rows]) == np.sign(c_p[p])).sum() for p in range(P)]
O2 = bool(all(abs(c_p) >= 0.5) and all(a >= 3 for a in core_agree) and all(np.sign(c_p) == o_best))

# hold-out direction genes for O3: same documented direction in every disease where documented
def direction(row):
    if row["kind"] in ("exact", "volcano", "heatmap"): return np.sign(row["value"])
    return {"up_gt2fold": 1, "down": -1, "up": 1}.get(row["kind"], 0)
hd = doc[doc["gene"].map(split) == "holdout"].copy()
hd["dir"] = hd.apply(direction, axis=1)
hd = hd[hd["dir"] != 0]
gdir = hd.groupby("gene")["dir"].agg(lambda s: s.iloc[0] if (s == s.iloc[0]).all() else 0)
o3_genes = [g for g, v in gdir.items() if v != 0 and g in gidx]
o3_dir = np.array([gdir[g] for g in o3_genes])
oriented = o_best[:, None] * Dp[:, [gidx[g] for g in o3_genes]]
o3_pair_frac = (np.sign(oriented) == o3_dir).mean(1)
o3_pooled_frac = float((np.sign(oriented.mean(0)) == o3_dir).mean())
O3 = bool(all(o3_pair_frac >= 0.70) and o3_pooled_frac >= 0.90)

# variance deciles (treatment-agnostic), used by the nulls
var = X.var(1)
dec = pd.qcut(var, 10, labels=False)
by_dec = {k: np.where(dec == k)[0] for k in range(10)}
sel_genes = sorted(g for g in ident if split.get(g) == "selection")

def null_gmap(rng, keep_core):
    gm = dict(ident)  # hold-out genes are not used by the score; they keep identity
    used = set()
    for g in sel_genes:
        if keep_core and g in CORE: continue
        pool = by_dec[int(dec[ident[g]])]
        while True:
            c = int(rng.choice(pool))
            if c not in used: break
        used.add(c); gm[g] = c
    return gm

def run_null(keep_core, stream):
    rng = np.random.default_rng([SEED, stream])
    vals = np.empty(B_NULL)
    for b in range(B_NULL):
        Tn = full_table(disease_tables(make_spec(null_gmap(rng, keep_core)), Dp, X))
        vals[b] = Tn.max() if not keep_core else s_d(Tn)[0]
    return vals

null_O = run_null(False, 2)
p_O = float((1 + (null_O >= Tbest).sum()) / (B_NULL + 1))
print(f"O4: p_O = {p_O:.5f}, null max {null_O.max():.4f}; {time.time()-t0:.0f} s")
level_O = bool(pairing_ok and O2 and O3 and p_O < 0.001)

# ------------------------------------------------------------------ Level D
null_D = run_null(True, 3)
p_D = float((1 + (null_D >= SD_obs).sum()) / (B_NULL + 1))
D1 = (Tbest - second_part_T) >= 0.05
# per-disease margins: best layout in which disease d has a different pair set
margin_d = {}
for di, d in enumerate(DIS):
    alt = [per_part[i] for i, pt in enumerate(PARTS) if pt[di] != part_best[di]]
    margin_d[d] = float(Tbest - max(alt))
rngb = np.random.default_rng([SEED, 4])
boot_part, boot_d = 0, {d: 0 for d in DIS}
for b in range(B_BOOT):
    draw = rngb.choice(sel_genes, len(sel_genes), replace=True)
    w = {g: 0 for g in sel_genes}
    for g in draw: w[g] += 1
    gm = {g: ident[g] for g in sel_genes if w[g] > 0}
    Tb = full_table(disease_tables(make_spec(gm, w), Dp, X))
    pb = PARTS[int(np.argmax(Tb.max(1)))]
    boot_part += int(pb == part_best)
    for di, d in enumerate(DIS): boot_d[d] += int(pb[di] == part_best[di])
D2 = boot_part >= 0.95 * B_BOOT
print(f"D: margin {Tbest-second_part_T:.4f}, p_D {p_D:.5f}, bootstrap {boot_part}/{B_BOOT}, per disease {boot_d}; {time.time()-t0:.0f} s")

# D4 hold-out under the chosen layout
hold_items = numeric_items("holdout")
D4 = {}
detail_hold = []
assign = {}
for di, d in enumerate(DIS):
    S = part_best[di]
    o = o_best[list(S)]
    lab = tabs[d]["lab"][SUBIDX[d][S], sum(((1 if x == -1 else 0) << j) for j, x in enumerate(o))]
    perm = PERMS[d][lab]
    tr = [Mstar[p][0] if o[j] == 1 else Mstar[p][1] for j, p in enumerate(S)]
    un = [Mstar[p][1] if o[j] == 1 else Mstar[p][0] for j, p in enumerate(S)]
    assign[d] = [dict(heatmap_individual=f"P{i+1}", pair=[CH[Mstar[S[perm[i]]][0]], CH[Mstar[S[perm[i]]][1]]], treated=CH[tr[perm[i]]], untreated=CH[un[perm[i]]]) for i in range(K[d])]
    ok_items = True; n_num = 0
    for _, it in hold_items[hold_items["disease"] == d].iterrows():
        if not it["quantified"]:
            detail_hold.append(dict(disease=d, gene=it["gene"], kind=it["kind"], published=it["value"], ours=None, passed=None, note="not quantified")); continue
        lfc = float((o * Dp[list(S)][:, gidx[it["gene"]]]).mean())
        k_ = it["kind"]
        if k_ in ("exact", "volcano"):
            n_num += 1; ps = bool(np.sign(lfc) == np.sign(it["value"]) and abs(lfc - it["value"]) <= 0.5)
        elif k_ == "unchanged": ps = abs(lfc) < 0.58
        else: ps = bool(np.sign(lfc) == {"up_gt2fold": 1, "up": 1, "down": -1}[k_])
        ok_items &= ps
        detail_hold.append(dict(disease=d, gene=it["gene"], kind=k_, published=it["value"], ours=round(lfc, 3), passed=bool(ps), note=""))
    # heatmap hold-out
    Hh = heat_matrix(d, "holdout")
    rows = [gidx[g] for g in Hh.index]; Hz = rowstd(Hh.to_numpy(float))
    def hr(trc, unc):
        Dm = rowstd(X[np.ix_(rows, trc + unc)])
        okr = np.isfinite(Dm).all(1) & np.isfinite(Hz).all(1)
        return float(np.corrcoef(Dm[okr].ravel(), Hz[okr].ravel())[0, 1])
    r_assigned = hr([tr[perm[i]] for i in range(K[d])], [un[perm[i]] for i in range(K[d])])
    def best_alt(pairs_alt):
        best = -np.inf
        for sub in itertools.combinations(pairs_alt, K[d]):
            t_ = [Mstar[p][0] if o_best[p] == 1 else Mstar[p][1] for p in sub]
            u_ = [Mstar[p][1] if o_best[p] == 1 else Mstar[p][0] for p in sub]
            for pm in itertools.permutations(range(K[d])):
                best = max(best, hr([t_[i] for i in pm], [u_[i] for i in pm]))
        return best
    if d in ("PMM2", "ALG2"):
        other = "ALG2" if d == "PMM2" else "PMM2"
        alts = {other: best_alt(list(part_best[DIS.index(other)]))}
    else:
        alts = {o_: best_alt(list(part_best[DIS.index(o_)])) for o_ in ("PMM2", "ALG2")}
    heat_ok = r_assigned >= 0.5 and all(r_assigned > v for v in alts.values())
    D4[d] = dict(numeric_and_directional_items_pass=bool(ok_items), n_numeric_quantified=n_num, heatmap_holdout_r=round(r_assigned, 4),
                 heatmap_holdout_r_alternatives={k: round(v, 4) for k, v in alts.items()}, heatmap_ok=bool(heat_ok), passed=bool(ok_items and heat_ok))
pd.DataFrame(detail_hold).to_csv(DET / "holdout_items.csv", index=False)
n_num_total = sum(v["n_numeric_quantified"] for v in D4.values())
min_evidence = n_num_total >= 6 and all(v["n_numeric_quantified"] >= 1 for v in D4.values())

# D5 sex check (veto only)
sx = pd.read_csv(G / "data/sex_markers.csv")
sexinfo = dict(markers=sorted(sx["symbol"].tolist()), informative=False)
veto_total, veto_d = False, {d: False for d in DIS}
if len(sx):
    SL = np.log2(sx[[f'ab_{c}' for c in CH]].to_numpy(float)) - chan_med
    pair_score = np.array([np.nanmean(SL[:, [a, b]]) for a, b in Mstar])
    srt = np.sort(pair_score)[::-1]
    gap = float(srt[3] - srt[4])
    sexinfo.update(pair_scores={f"{CH[a]}+{CH[b]}": round(float(s), 3) for (a, b), s in zip(Mstar, pair_score)}, gap_4th_5th=round(gap, 3), informative=gap >= 1.0)
    if gap >= 1.0:
        thr = (srt[3] + srt[4]) / 2
        male = pair_score > thr
        exp = {"PMM2": 2, "ALG2": 2, "ALG11": 0}
        obs = {d: int(male[list(part_best[di])].sum()) for di, d in enumerate(DIS)}
        incons = sum(abs(obs[d] - exp[d]) for d in DIS)
        veto_total = incons >= 2
        veto_d = {d: obs[d] != exp[d] for d in DIS}
        sexinfo.update(male_count_by_disease=obs, expected=exp, inconsistent_pairs=incons, veto_level_D=veto_total)
level_D = bool(level_O and D1 and D2 and p_D < 0.001 and all(v["passed"] for v in D4.values()) and min_evidence and not veto_total)
per_disease = {}
for d in DIS:
    per_disease[d] = dict(margin=round(margin_d[d], 4), bootstrap_same_set=f"{boot_d[d]}/{B_BOOT}", D4=D4[d]["passed"], sex_veto=bool(veto_d[d]),
                          identified=bool(level_O and p_D < 0.001 and D4[d]["passed"] and not veto_d[d] and margin_d[d] >= 0.05 and boot_d[d] >= 0.95 * B_BOOT))

# ------------------------------------------------------------------ Level T (addendum A), only if Level O failed only through pairing
level_T = None
only_pairing_failed = not pairing_ok  # addendum A, interpretation logged in DEVIATIONS.md: O2 and O3 are defined on the pairs, so they are not evaluable when the pairing is not accepted
if not level_O and only_pairing_failed:
    def tsplit(rows):
        Z = X[rows]; Z = (Z - Z.mean(1, keepdims=True)) / Z.std(1, keepdims=True)
        sc = Z.mean(0); o_ = np.argsort(-sc)
        tr_ = set(o_[:8].tolist()); s8, s9 = sc[o_[7]], sc[o_[8]]
        g1, g2 = sc[o_[:8]], sc[o_[8:]]
        psd = np.sqrt((g1.var(ddof=1) + g2.var(ddof=1)) / 2)
        return tr_, (s8 - s9) / psd, sc
    trT, gT, scT = tsplit(core_rows)
    rngt = np.random.default_rng([SEED, 5]); sameT = 0
    for b in range(B_PAIR):
        rr = [core_rows[i] for i in rngt.integers(0, len(core_rows), len(core_rows))]
        sameT += int(tsplit(rr)[0] == trT)
    trl, unl = sorted(trT), [c for c in range(16) if c not in trT]
    diff = X[:, trl].mean(1) - X[:, unl].mean(1)
    T3 = float((np.sign(diff[[gidx[g] for g in o3_genes]]) == o3_dir).mean())
    rngn = np.random.default_rng([SEED, 6]); nullg = np.empty(B_NULL)
    for b in range(B_NULL):
        rr, used = [], set()
        for r_ in core_rows:
            pool = by_dec[int(dec[r_])]
            while True:
                c = int(rngn.choice(pool))
                if c not in used: break
            used.add(c); rr.append(c)
        nullg[b] = tsplit(rr)[1]
    p_T = float((1 + (nullg >= gT).sum()) / (B_NULL + 1))
    level_T = dict(treated=[CH[c] for c in trl], g=round(float(gT), 4), T1=bool(gT >= 1.0), T2_same=f"{sameT}/{B_PAIR}", T2=bool(sameT >= 0.99 * B_PAIR),
                   T3_fraction=round(T3, 4), T3=bool(T3 >= 0.90), p_T=p_T, T4=bool(p_T < 0.001), channel_scores={CH[c]: round(float(scT[c]), 3) for c in range(16)})
    level_T["accepted"] = bool(level_T["T1"] and level_T["T2"] and level_T["T3"] and level_T["T4"])

# ------------------------------------------------------------------ Figure 1B layout (reported only)
fig1b = dict(pairing_equals_best=Mstar == fig1b_pairs)
fb_part = []
if Mstar == fig1b_pairs:
    idx = {p: i for i, p in enumerate(Mstar)}
    part = (tuple(idx[p] for p in fig1b_pairs[:3]), tuple(idx[p] for p in fig1b_pairs[3:6]), tuple(idx[p] for p in fig1b_pairs[6:]))
    ovf = 0
    for p in range(P): ovf |= (1 << p)   # second channel of every pair (S4-S6, S10-S12, S15-S16) treated
    pi = PARTS.index(part)
    fig1b.update(T=float(T[pi, ovf]), rank=int((T > T[pi, ovf]).sum() + 1))
else:
    fig1b.update(note="not rankable within the searched space because the Figure 1B pairing differs from the data pairing M*")
    fig1b["figure1B_pairs"] = [[CH[a], CH[b]] for a, b in fig1b_pairs]

# ------------------------------------------------------------------ outputs
flat = [(T[i, j], i, j) for i in range(560) for j in range(256)]
top = sorted(flat, reverse=True)[:10]
cand = []
for rank, (t, i, j) in enumerate(top, 1):
    o = [1 if (j >> p) & 1 == 0 else -1 for p in range(P)]
    cand.append(dict(rank=rank, T=round(float(t), 5), **{f"{d}_pairs": ";".join(f"{CH[Mstar[p][0]]}/{CH[Mstar[p][1]]}" for p in PARTS[i][di]) for di, d in enumerate(DIS)},
                     treated_channels=";".join(CH[Mstar[p][0] if o[p] == 1 else Mstar[p][1]] for p in range(P))))
if "T" in fig1b:
    cand.append(dict(rank=fig1b["rank"], T=round(fig1b["T"], 5), PMM2_pairs="Figure 1B order", ALG2_pairs="", ALG11_pairs="", treated_channels="S4-S6, S10-S12, S15-S16"))
pd.DataFrame(cand).to_csv(OUT / "layout_candidates.csv", index=False)

acc = dict(label="layout reconstructed", protocol_sha256=dict(v1_0="ce58ff5fd83e74974a90f298e06374ac95ccb3570b7c03c27a51d063e34538da", addendum_v1_1="1c5e544188f1ecba3ca788ca9927650fffd3463a1729a6edc746bd5d884becd9"),
           n_proteins=n_prot, pairing=pairing,
           orientation=dict(core_scores={f"{CH[a]}/{CH[b]}": round(float(c), 3) for (a, b), c in zip(Mstar, c_p)}, core_genes_agreeing=[int(x) for x in core_agree],
                            best_layout_orientation=[int(x) for x in o_best], O2=O2,
                            O3_genes=o3_genes, O3_pair_fractions=[round(float(x), 3) for x in o3_pair_frac], O3_pooled_fraction=round(o3_pooled_frac, 3), O3=O3),
           search=dict(layouts=143360, labelled_layouts=10321920, T_best=round(Tbest, 5), T_best_other_partition=round(second_part_T, 5), margin=round(Tbest - second_part_T, 5),
                       S_D=round(SD_obs, 5), components={d: dict(heatmap_r=round(float(tabs[d]["r"][SUBIDX[d][part_best[di]], sum(((1 if x == -1 else 0) << j) for j, x in enumerate(o_best[list(part_best[di])]))]), 4),
                                                                 numeric_loss_sum=round(float(tabs[d]["lsum"][SUBIDX[d][part_best[di]], sum(((1 if x == -1 else 0) << j) for j, x in enumerate(o_best[list(part_best[di])]))]), 4))
                                                        for di, d in enumerate(DIS)}, n_selection_numeric_items=spec[2]),
           O4=dict(p_O=p_O, B=B_NULL, null_max=round(float(null_O.max()), 5), null_median=round(float(np.median(null_O)), 5)),
           level_O_accepted=level_O,
           D=dict(D1_margin_ok=bool(D1), D2_bootstrap_same=f"{boot_part}/{B_BOOT}", D2=bool(D2), D3_p_D=p_D, D3_null_max=round(float(null_D.max()), 5), D4=D4, min_evidence=bool(min_evidence),
                  n_holdout_numeric_quantified=n_num_total, D5_sex=sexinfo),
           level_D_accepted=level_D, per_disease=per_disease, assignment=assign, level_T=level_T, figure1B=fig1b)
print(f"total {time.time() - t0:.0f} s")
(OUT / "layout_acceptance.json").write_text(json.dumps(acc, indent=1, default=lambda x: x.item() if hasattr(x, "item") else str(x)))
print(json.dumps({k: acc[k] for k in ["level_O_accepted", "level_D_accepted", "per_disease"]}, default=str))
