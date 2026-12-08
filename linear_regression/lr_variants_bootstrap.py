"""Table 1 rows of the linear regression variants (Linear, Quadratic, Joint, All):
the procedure of classical_regressions.ipynb (10-fold CV, KFold(shuffle, seed 42);
model of the fold with the lowest validation NMSE; 1000 bootstrap resamples of
1000 samples with random_state 42 + i from the training data and from the test
data bias_val_e3.csv; features Z-scored with the training means and standard
deviations, for numerical precision, as fit_lr_surrogate.py; NMSE = MSE / Var, Eq. 7), for both targets, printed with
enough digits to give each standard deviation to two significant figures (11/21).

Writes results/lr_variants_bootstrap.csv and the predictions
results/lr_variants_pred_{train,test}.csv, which lr_variants_table1.m bootstraps with
the resamples of Table 1 (table1_bootstrap.m).

    python lr_variants_bootstrap.py
"""
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.linear_model import LinearRegression
from sklearn.model_selection import KFold
from sklearn.utils import resample

HERE = Path(__file__).resolve().parent
DATA = HERE.parent / "data" / "data_baseline_models" / "e3_data"
LIN = ["x1", "x2", "x3", "x4", "x5", "x6"]


def build(d):
    df = pd.DataFrame({"x1": d["gamma1"], "x2": d["lambda1"], "x3": d["delta"],
                       "x4": d["epsilon"], "x5": d["NRow"], "x6": d["NCol"]})
    for i, a in enumerate(LIN):
        for b in LIN[i + 1:]:
            df[a + b] = df[a] * df[b]
    for a in LIN:
        df[a + a] = df[a] ** 2
    return df


def nmse(y, p):
    return np.mean((y - p) ** 2) / np.var(y)


quad = LIN + [a + a for a in LIN]
joint = LIN + [a + b for i, a in enumerate(LIN) for b in LIN[i + 1:]]
train, test = pd.read_csv(DATA / "bias_train_e3.csv"), pd.read_csv(DATA / "bias_val_e3.csv")
Ftr, Fte = build(train), build(test)
rows = []
pred_tr, pred_te = pd.DataFrame(), pd.DataFrame()
for target, name in [("FValue", "phi_tau"), ("W1", "Delta_tau")]:
    ytr, yte = train[target].to_numpy(), test[target].to_numpy()
    for vname, cols in [("Linear", LIN), ("Quadratic", quad), ("Joint", joint), ("All", list(Ftr.columns))]:
        Xtr, Xte = Ftr[cols].to_numpy(), Fte[cols].to_numpy()
        mu, sd = Xtr.mean(0), Xtr.std(0)          # z-scored for precision (as fit_lr_surrogate.py, 11/19)
        Xtr, Xte = (Xtr - mu) / sd, (Xte - mu) / sd
        best, best_n = None, np.inf
        for tr, va in KFold(10, shuffle=True, random_state=42).split(Xtr):
            m = LinearRegression().fit(Xtr[tr], ytr[tr])
            n = nmse(ytr[va], m.predict(Xtr[va]))
            if n < best_n:
                best, best_n = m, n
        pred_tr[f"{name}_{vname}"] = best.predict(Xtr)
        pred_te[f"{name}_{vname}"] = best.predict(Xte)
        bt, be = [], []
        for i in range(1000):
            X, y = resample(Xte, yte, n_samples=1000, random_state=42 + i)
            be.append(nmse(y, best.predict(X)))
            X, y = resample(Xtr, ytr, n_samples=1000, random_state=42 + i)
            bt.append(nmse(y, best.predict(X)))
        rows.append(dict(target=name, variant=vname, train_mean=np.mean(bt), train_sd=np.std(bt),
                         test_mean=np.mean(be), test_sd=np.std(be)))
T = pd.DataFrame(rows)
T.to_csv(HERE / "results" / "lr_variants_bootstrap.csv", index=False)
# predictions of the selected model of each variant, for the common Table 1 bootstrap
# (network_validation/gp_manuscript/lr_variants_table1.m)
pred_tr.to_csv(HERE / "results" / "lr_variants_pred_train.csv", index=False, float_format="%.10e")
pred_te.to_csv(HERE / "results" / "lr_variants_pred_test.csv", index=False, float_format="%.10e")
print(T.to_string(float_format=lambda v: f"{v:.5f}"))
