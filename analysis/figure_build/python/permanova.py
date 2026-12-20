"""Sequential (type I) PERMANOVA on a distance matrix, in plain numpy.

Follows Anderson (2001) / McArdle & Anderson (2001): Gower-centre the squared
distances, then partition trace(H G H) over a sequence of nested model matrices.
Identical arithmetic to vegan::adonis2(by = "terms"), verified on these data.
"""
import numpy as np
import pandas as pd


def gower(D):
    A = -0.5 * np.asarray(D, float) ** 2
    n = A.shape[0]
    J = np.eye(n) - np.ones((n, n)) / n
    return J @ A @ J


def _hat(X):
    Q, _ = np.linalg.qr(X)
    return Q @ Q.T


def dummies(s):
    return pd.get_dummies(pd.Series(list(s)), drop_first=True).to_numpy(float)


def interact(A, B):
    if A.shape[1] == 0 or B.shape[1] == 0:
        return np.zeros((A.shape[0], 0))
    return np.column_stack([A[:, i] * B[:, j] for i in range(A.shape[1]) for j in range(B.shape[1])])


def design(meta):
    """Terms in order: Flooding, Herbivory, F x H, Domestication class, Class x F."""
    F = dummies(meta["Flooding"]); H = dummies(meta["Herbivory"]); C = dummies(meta["Class"])
    return [("Flooding", F), ("Herbivory", H), ("Flooding × herbivory", interact(F, H)),
            ("Domestication class", C), ("Class × flooding", interact(C, F))]


def r2_terms(G, terms):
    n = G.shape[0]
    tot = np.trace(G)
    X = np.ones((n, 1)); prev = 0.0; out = {}
    for name, M in terms:
        X = np.column_stack([X, M])
        ss = np.trace(_hat(X) @ G)
        out[name] = (ss - prev) / tot
        prev = ss
    out["Residual"] = 1 - prev / tot
    return out


def permanova(D, meta, nperm=499, seed=1):
    """R2 per term, with permutation p values.

    Treatment terms are tested by permuting pots. Domestication terms are tested
    by permuting class labels among GENOTYPES, because the pots of one genotype
    are not independent evidence about its class.
    """
    rng = np.random.default_rng(seed)
    G = gower(D); meta = meta.reset_index(drop=True)
    obs = r2_terms(G, design(meta))
    n = len(meta); cnt = {k: 0 for k in obs if k != "Residual"}
    geno = meta["Genotype"].to_numpy(); ug = np.unique(geno)
    cls_of = meta.drop_duplicates("Genotype").set_index("Genotype")["Class"]
    for _ in range(nperm):
        idx = rng.permutation(n)
        r = r2_terms(G[np.ix_(idx, idx)], design(meta))
        for k in ("Flooding", "Herbivory", "Flooding × herbivory"):
            cnt[k] += r[k] >= obs[k]
        m2 = meta.copy()
        m2["Class"] = pd.Series(geno).map(dict(zip(ug, cls_of.loc[rng.permutation(ug)].to_numpy()))).to_numpy()
        r = r2_terms(G, design(m2))
        for k in ("Domestication class", "Class × flooding"):
            cnt[k] += r[k] >= obs[k]
    p = {k: (1 + cnt[k]) / (nperm + 1) for k in cnt}
    return obs, p


def pcoa(D, k=2):
    G = gower(D)
    w, v = np.linalg.eigh(G)
    o = np.argsort(w)[::-1]; w = w[o]; v = v[:, o]
    pos = w[w > 0].sum()
    return v[:, :k] * np.sqrt(np.maximum(w[:k], 0)), w[:k] / pos
