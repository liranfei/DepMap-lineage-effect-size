"""Does discovery effect size predict replication beyond discovery significance?

Uses the disjoint discovery/replication design of sanger_disjoint.py: discovery = 856 DepMap 26Q1
lines without a Project Score (KY) screen; replication = Sanger Project Score Chronos data.
Pairs: discovery q < 0.05 with negative selectivity that are testable in the Sanger data (as in
sanger_disjoint_bands.csv). Replication: Sanger q < 0.05 with negative selectivity.
Logistic regressions of replication on discovery selectivity (per 0.1 more negative) and on
discovery -log10 q (per unit), alone and together, optionally with log2 target-lineage size;
standard errors clustered by lineage. Output: results/effect_vs_significance.json."""
import json
import os
import numpy as np
import pandas as pd
import statsmodels.formula.api as smf

O = os.environ.get("RESULTS_DIR", "results") + "/"
td = pd.read_csv(O + "all_tests_noKY.csv.gz"); ts = pd.read_csv(O + "all_tests_sanger.csv.gz")
M = td.merge(ts, on=["Gene", "Lineage"], suffixes=("_disc", "_S"))
Ms = M[(M.q_value_disc < 0.05) & (M.Selectivity_disc < 0) & M.q_value_S.notna()].copy()
Ms["rep"] = ((Ms.q_value_S < 0.05) & (Ms.Selectivity_S < 0)).astype(int)
Ms["eff"] = -Ms.Selectivity_disc / 0.1                      # per 0.1 more negative selectivity
Ms["sig"] = -np.log10(Ms.q_value_disc)                      # per unit -log10 q
Ms["lsize"] = np.log2(Ms.n_target_disc)
assert len(Ms) == 2293 and Ms.rep.sum() == 557 + 24, (len(Ms), Ms.rep.sum())

R = dict(n_pairs=int(len(Ms)), n_replicated=int(Ms.rep.sum()),
         spearman_eff_sig=float(Ms[["eff", "sig"]].corr("spearman").iloc[0, 1]))
for name, f in [("effect_only", "rep ~ eff"), ("significance_only", "rep ~ sig"),
                ("both", "rep ~ eff + sig"), ("both_plus_size", "rep ~ eff + sig + lsize")]:
    m = smf.logit(f, Ms).fit(disp=0, cov_type="cluster", cov_kwds={"groups": pd.factorize(Ms.Lineage)[0]})
    R[name] = dict(aic=float(m.aic), **{f"{v}_OR": float(np.exp(m.params[v])) for v in m.params.index if v != "Intercept"},
                   **{f"{v}_CI": [float(x) for x in np.exp(m.conf_int().loc[v])] for v in m.params.index if v != "Intercept"},
                   **{f"{v}_p": float(m.pvalues[v]) for v in m.params.index if v != "Intercept"})
# within-lineage versions: lineage fixed effects, standard errors clustered by gene
gk = pd.factorize(Ms.Gene)[0]
for name, f in [("fe_effect_only", "rep ~ eff + C(Lineage)"), ("fe_significance_only", "rep ~ sig + C(Lineage)"),
                ("fe_both", "rep ~ eff + sig + C(Lineage)")]:
    m = smf.logit(f, Ms).fit(disp=0, cov_type="cluster", cov_kwds={"groups": gk})
    R[name] = dict(aic=float(m.aic), **{f"{v}_OR": float(np.exp(m.params[v])) for v in ("eff", "sig") if v in m.params.index},
                   **{f"{v}_CI": [float(x) for x in np.exp(m.conf_int().loc[v])] for v in ("eff", "sig") if v in m.params.index},
                   **{f"{v}_p": float(m.pvalues[v]) for v in ("eff", "sig") if v in m.params.index})
# without the lymphoid lineage (lineage-clustered)
nl = Ms[Ms.Lineage != "lymphoid"]
m = smf.logit("rep ~ eff + sig", nl).fit(disp=0, cov_type="cluster", cov_kwds={"groups": pd.factorize(nl.Lineage)[0]})
R["both_without_lymphoid"] = dict(n=int(len(nl)), eff_OR=float(np.exp(m.params["eff"])),
                                  eff_CI=[float(x) for x in np.exp(m.conf_int().loc["eff"])], eff_p=float(m.pvalues["eff"]))
# replication by selectivity band within tertiles of discovery significance
Ms["sig_tertile"] = pd.qcut(Ms.sig, 3, labels=["low", "mid", "high"])
Ms["band"] = pd.cut(Ms.Selectivity_disc, [-np.inf, -0.5, -0.3, 0], right=False).astype(str)
tab = Ms.groupby(["sig_tertile", "band"], observed=True).rep.agg(["size", "sum", "mean"]).reset_index()
R["by_significance_tertile_and_band"] = tab.to_dict("records")
json.dump(R, open(O + "effect_vs_significance.json", "w"), indent=1, default=str)
print(json.dumps(R, indent=1, default=str))
