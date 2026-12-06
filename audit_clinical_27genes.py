#!/usr/bin/env python3
"""
audit_clinical_27genes.py
Reproducible clinical audit: Frozen BurB62_c6 (R=12 A, c=6) vs AlphaMissense
and structural controls across 27 curated human disease genes (21,874 ClinVar variants),
with 2,000-rep gene-level bootstrap 95% CIs, Holm-Bonferroni adjustment,
variant-weighted metrics, and AlphaFold2 pLDDT >= 70 vs < 70 stratification.

License: PolyForm Noncommercial License 1.0.0 (source-available)
Author:  Andres Sebastian Pirolo (ORCID: 0009-0004-3899-1222)
"""
import csv, io, json, time, urllib.request
import numpy as np
from scipy.stats import wilcoxon
from sklearn.metrics import roc_auc_score, average_precision_score

GENES_27 = [
    ("LDLR",   "P01130", "Metabolic_Lipid"),
    ("NPC1",   "O15118", "Metabolic_Lipid"),
    ("LPL",    "P06858", "Metabolic_Lipid"),
    ("ABCA1",  "O95477", "Metabolic_Lipid"),
    ("PAH",    "P00439", "Metabolic_Lipid"),
    ("GAA",    "P10253", "Metabolic_Lipid"),
    ("GLA",    "P06280", "Metabolic_Lipid"),
    ("GBA1",   "P04062", "Metabolic_Lipid"),
    ("TP53",   "P04637", "Hereditary_Cancer"),
    ("BRCA1",  "P38398", "Hereditary_Cancer"),
    ("MLH1",   "P40692", "Hereditary_Cancer"),
    ("MSH2",   "P43246", "Hereditary_Cancer"),
    ("MSH6",   "P52701", "Hereditary_Cancer"),
    ("PTEN",   "P60484", "Hereditary_Cancer"),
    ("VHL",    "P40337", "Hereditary_Cancer"),
    ("STK11",  "Q15831", "Hereditary_Cancer"),
    ("MYBPC3", "Q14896", "Cardio_Channel"),
    ("LMNA",   "P02545", "Cardio_Channel"),
    ("TNNT2",  "P45379", "Cardio_Channel"),
    ("TNNI3",  "P19429", "Cardio_Channel"),
    ("KCNQ1",  "P51787", "Cardio_Channel"),
    ("KCNH2",  "Q12809", "Cardio_Channel"),
    ("SCN5A",  "Q14524", "Cardio_Channel"),
    ("PCSK9",  "Q8NBP7", "GoF_Control"),
    ("BRAF",   "P15056", "GoF_Control"),
    ("KRAS",   "P01116", "GoF_Control"),
    ("RET",    "P07949", "GoF_Control"),
]

AA3TO1 = {
    "ALA":"A","ARG":"R","ASN":"N","ASP":"D","CYS":"C","GLN":"Q","GLU":"E",
    "GLY":"G","HIS":"H","ILE":"I","LEU":"L","LYS":"K","MET":"M","PHE":"F",
    "PRO":"P","SER":"S","THR":"T","TRP":"W","TYR":"Y","VAL":"V"
}
B62_ORDER = "ARNDCQEGHILKMFPSTWYV"
B62_ROWS = [
    [ 4,-1,-2,-2, 0,-1,-1, 0,-2,-1,-1,-1,-1,-2,-1, 1, 0,-3,-2, 0],
    [-1, 5, 0,-2,-3, 1, 0,-2, 0,-3,-2, 2,-1,-3,-2,-1,-1,-3,-2,-3],
    [-2, 0, 6, 1,-3, 0, 0, 0, 1,-3,-3, 0,-2,-3,-2, 1, 0,-4,-2,-3],
    [-2,-2, 1, 6,-3, 0, 2,-1,-1,-3,-4,-1,-3,-3,-1, 0,-1,-4,-3,-3],
    [ 0,-3,-3,-3, 9,-3,-4,-3,-3,-1,-1,-3,-1,-2,-3,-1,-1,-2,-2,-1],
    [-1, 1, 0, 0,-3, 5, 2,-2, 0,-3,-2, 1, 0,-3,-1, 0,-1,-2,-1,-2],
    [-1, 0, 0, 2,-4, 2, 5,-2, 0,-3,-3, 1,-2,-3,-1, 0,-1,-3,-2,-2],
    [ 0,-2, 0,-1,-3,-2,-2, 6,-2,-4,-4,-2,-3,-3,-2, 0,-2,-2,-3,-3],
    [-2, 0, 1,-1,-3, 0, 0,-2, 8,-3,-3,-1,-2,-1,-2,-1,-2,-2, 2,-3],
    [-1,-3,-3,-3,-1,-3,-3,-4,-3, 4, 2,-3, 1, 0,-3,-2,-1,-3,-1, 3],
    [-1,-2,-3,-4,-1,-2,-3,-4,-3, 2, 4,-2, 2, 0,-3,-2,-1,-2,-1, 1],
    [-1, 2, 0,-1,-3, 1, 1,-2,-1,-3,-2, 5,-1,-3,-1, 0,-1,-3,-2,-2],
    [-1,-1,-2,-3,-1, 0,-2,-3,-2, 1, 2,-1, 5, 0,-2,-1,-1,-1,-1, 1],
    [-2,-3,-3,-3,-2,-3,-3,-3,-1, 0, 0,-3, 0, 6,-4,-2,-2, 1, 3,-1],
    [-1,-2,-2,-1,-3,-1,-1,-2,-2,-3,-3,-1,-2,-4, 7,-1,-1,-4,-3,-2],
    [ 1,-1, 1, 0,-1, 0, 0, 0,-1,-2,-2, 0,-1,-2,-1, 4, 1,-3,-2,-2],
    [ 0,-1, 0,-1,-1,-1,-1,-2,-2,-1,-1,-1,-1,-2,-1, 1, 5,-2,-2, 0],
    [-3,-3,-4,-4,-2,-2,-3,-2,-2,-3,-2,-3,-1, 1,-4,-3,-2,11, 2,-3],
    [-2,-2,-2,-3,-2,-1,-2,-3, 2,-1,-1,-2,-1, 3,-3,-2,-2, 2, 7,-1],
    [ 0,-3,-3,-3,-1,-2,-2,-3,-3, 3, 1,-2, 1,-1,-2,-2, 0,-3,-1, 4],
]
B62 = {(a, b): B62_ROWS[i][j] for i, a in enumerate(B62_ORDER) for j, b in enumerate(B62_ORDER)}

def zscore(x):
    s = np.std(x)
    return (x - np.mean(x)) / s if s > 1e-12 else np.zeros_like(x)

def fetch_af2_and_am(uid):
    meta = json.loads(urllib.request.urlopen(f"https://alphafold.ebi.ac.uk/api/prediction/{uid}", timeout=30).read().decode("utf-8"))[0]
    raw_pdb = urllib.request.urlopen(meta["pdbUrl"], timeout=30).read().decode("utf-8")
    cb, ca, plddt, seq = {}, {}, {}, {}
    for line in raw_pdb.splitlines():
        if not line.startswith("ATOM  "): continue
        aname = line[12:16].strip()
        if aname not in ("CB", "CA"): continue
        resn, resi = line[17:20].strip(), int(line[22:26])
        xyz = np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])])
        if aname == "CA":
            ca[resi] = xyz; plddt[resi] = float(line[60:66])
            if resn in AA3TO1: seq[resi] = AA3TO1[resn]
        else:
            cb[resi] = xyz
    pos = sorted(ca.keys())
    coords = np.array([cb.get(p, ca[p]) for p in pos])
    d2 = np.sum((coords[:, None, :] - coords[None, :, :]) ** 2, axis=-1)
    K = np.exp(-d2 / 144.0); np.fill_diagonal(K, 0.0)
    wmap = {p: float(w) for p, w in zip(pos, K.sum(axis=1))}
    am_url = meta.get("amAnnotationsUrl") or f"https://alphafold.ebi.ac.uk/files/AF-{uid}-F1-aa-substitutions.csv"
    raw_am = urllib.request.urlopen(am_url, timeout=30).read().decode("utf-8")
    am = {}
    for row in csv.DictReader(io.StringIO(raw_am)):
        pv = row["protein_variant"].strip()
        am[(int(pv[1:-1]), pv[0], pv[-1])] = float(row["am_pathogenicity"])
    return wmap, plddt, seq, am

def fetch_clinvar(uid):
    url = f"https://www.ebi.ac.uk/proteins/api/variation/{uid}"
    req = urllib.request.Request(url, headers={"Accept": "application/json"})
    data = json.loads(urllib.request.urlopen(req, timeout=30).read().decode("utf-8"))
    out = {}
    for f in data.get("features", []):
        if f.get("type") != "VARIANT": continue
        wt, mt = f.get("wildType", ""), f.get("mutatedType", "")
        if len(wt) != 1 or len(mt) != 1 or wt not in B62_ORDER or mt not in B62_ORDER or wt == mt: continue
        pos = int(f.get("begin", -1))
        sigs = [cs.get("type", "").lower() for cs in f.get("clinicalSignificances", [])]
        has_p = any("pathogenic" in s and "benign" not in s for s in sigs)
        has_b = any("benign" in s and "pathogenic" not in s for s in sigs)
        if has_p and not has_b: out[(pos, wt, mt)] = 1
        elif has_b and not has_p: out[(pos, wt, mt)] = 0
    return out

def boot_ci(a, b, n_boot=2000, seed=42):
    rng = np.random.default_rng(seed)
    d = np.asarray(a) - np.asarray(b)
    idx = rng.integers(0, len(d), size=(n_boot, len(d)))
    m = d[idx].mean(axis=1)
    return float(d.mean()), float(np.percentile(m, 2.5)), float(np.percentile(m, 97.5))

def holm_adjust(pvals):
    m = len(pvals)
    order = np.argsort(pvals)
    adj = np.empty(m); prev = 0.0
    for rank, idx in enumerate(order):
        val = min(1.0, max(prev, pvals[idx] * (m - rank)))
        adj[idx] = val; prev = val
    return adj

def main():
    t0 = time.time()
    rows, fold_rows, dis_rows = [], [], []
    for gene, uid, grp in GENES_27:
        wmap, pmap, seq, am_map = fetch_af2_and_am(uid)
        vdict = fetch_clinvar(uid)
        valid = [(pos, wt, mt, y, am_map[(pos, wt, mt)])
                 for (pos, wt, mt), y in vdict.items()
                 if pos in wmap and seq.get(pos) == wt and (pos, wt, mt) in am_map]
        y  = np.array([v[3] for v in valid])
        w  = np.array([wmap[v[0]] for v in valid])
        b  = np.array([B62[(v[1], v[2])] for v in valid])
        pl = np.array([pmap[v[0]] for v in valid])
        am = np.array([v[4] for v in valid])
        bur_risk = -w * (b - 6.0)
        am_bur = zscore(am) + zscore(bur_risk)
        am_wcn = zscore(am) + zscore(w)
        rows.append(dict(gene=gene, grp=grp, N=len(y),
                         Bur=roc_auc_score(y, bur_risk), AM=roc_auc_score(y, am),
                         AM_Bur=roc_auc_score(y, am_bur), AM_WCN=roc_auc_score(y, am_wcn),
                         PR_AM=average_precision_score(y, am), PR_AM_Bur=average_precision_score(y, am_bur)))
        for mask, bucket in [(pl >= 70, fold_rows), (pl < 70, dis_rows)]:
            if mask.sum() >= 5 and len(np.unique(y[mask])) == 2:
                bucket.append(dict(gene=gene, N=int(mask.sum()),
                                   Bur=roc_auc_score(y[mask], bur_risk[mask]),
                                   AM=roc_auc_score(y[mask], am[mask]),
                                   AM_Bur=roc_auc_score(y[mask], am_bur[mask])))
    print(f"[DONE] {len(rows)} genes ({sum(r['N'] for r in rows):,} variants) in {time.time()-t0:.1f}s")
    comps = [
        ("AM vs Bur (ROC)",           [r["AM"] for r in rows],        [r["Bur"] for r in rows]),
        ("AM+Bur vs AM (ROC)",        [r["AM_Bur"] for r in rows],    [r["AM"] for r in rows]),
        ("AM+WCN vs AM (ROC)",        [r["AM_WCN"] for r in rows],    [r["AM"] for r in rows]),
        ("AM+Bur vs AM (PR)",         [r["PR_AM_Bur"] for r in rows], [r["PR_AM"] for r in rows]),
        ("Folded_pL70: AM+Bur vs AM", [r["AM_Bur"] for r in fold_rows], [r["AM"] for r in fold_rows]),
        ("Disord_pL70: AM+Bur vs AM", [r["AM_Bur"] for r in dis_rows],  [r["AM"] for r in dis_rows]),
    ]
    pvals = [wilcoxon(a, b).pvalue for _, a, b in comps]
    pholm = holm_adjust(pvals)
    for (name, a, b), p, ph in zip(comps, pvals, pholm):
        d, lo, hi = boot_ci(a, b)
        print(f"{name:28s} | d={d:+.4f} | CI=[{lo:+.4f}, {hi:+.4f}] | wins={sum(x>y for x,y in zip(a,b))}/{len(a)} | p={p:.2e} | p_Holm={ph:.2e}")

if __name__ == "__main__":
    main()
