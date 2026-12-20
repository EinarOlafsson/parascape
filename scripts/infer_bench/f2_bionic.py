"""BIONIC-style network integration: one graph convolution per network, fused into one space.

Forster, Li, Boone and colleagues, "BIONIC: biological network integration using convolutions"
(Nature Methods 2022). Each input network gets its OWN graph convolutional network, so the
parameters that read a network are never shared with another one; the per-network features are
fused into a single gene representation, and the training signal is reconstruction of every input
network from that shared representation. Nothing is asked to be on a common scale, which is the
reason it suits a corpus of studies measured in different ways (Einar 2026-12-20).

This is a reimplementation of the architecture, not the authors' package: `bionic` and
`torch_geometric` are not installed here and the environments on this machine are not to be
changed, so the convolution is written directly as a sparse normalised adjacency product. Say
"BIONIC-style" in the paper, and cite the paper for the idea.
"""
from __future__ import annotations

import os
import numpy as np

#: a dense 8,140 x 8,140 network per input would be 265 MB; the convolution only ever needs the
#: neighbours, so each network is sparsified to its strongest links before anything is trained
#: 300 epochs at 1e-3 left the loss still falling and scored 0.6 % pair precision, which measures
#: the training, not the method. 1,500 epochs at 5e-3 reaches a plateau and 42.7 %, beside 39.9 %
#: for Mashup, so those are the defaults the staircase arm runs (pilots of 2026-12-20).
KNN = int(os.environ.get("F2_BIONIC_KNN", 10))
DIM = int(os.environ.get("F2_BIONIC_DIM", 128))
EPOCHS = int(os.environ.get("F2_BIONIC_EPOCHS", 1500))
BATCH = 1024
LR = float(os.environ.get("F2_BIONIC_LR", 5e-3))


def _sparse_knn(S, k=KNN):
    """The kNN graph of one similarity matrix, symmetrised and degree-normalised."""
    import torch
    n = S.shape[0]
    A = np.asarray(S, np.float32).copy()
    np.fill_diagonal(A, -np.inf)
    idx = np.argpartition(-A, kth=min(k, n - 2), axis=1)[:, :k]
    rows = np.repeat(np.arange(n), idx.shape[1])
    cols = idx.ravel()
    val = np.clip(A[rows, cols], 0.0, None)
    # symmetric: a link counts whichever end found it
    r = np.concatenate([rows, cols])
    c = np.concatenate([cols, rows])
    v = np.concatenate([val, val]).astype(np.float32)
    deg = np.zeros(n, np.float32)
    np.add.at(deg, r, v)
    deg[deg <= 0] = 1.0
    v = v / np.sqrt(deg[r] * deg[c])
    i = torch.as_tensor(np.vstack([r, c]), dtype=torch.long)
    return torch.sparse_coo_tensor(i, torch.as_tensor(v), (n, n)).coalesce()


def integrate(sims, dim=DIM, epochs=EPOCHS, seed=0, log=print):
    """One gene x dim representation fitted to reconstruct every network it was built from."""
    import torch
    torch.manual_seed(seed)
    dev = "cuda" if torch.cuda.is_available() else "cpu"
    n = sims[0].shape[0]
    A = [_sparse_knn(S).to(dev) for S in sims]
    # the reconstruction target of a batch is a small block of each network, so the networks are
    # kept dense on the HOST in half precision (132 MB each) and only the block crosses to the GPU
    T = [a.to_dense().cpu().numpy().astype(np.float16) for a in A]
    X = torch.nn.Parameter(torch.randn(n, dim, device=dev) * 0.05)
    W1 = torch.nn.ParameterList([torch.nn.Parameter(torch.randn(dim, dim, device=dev) * 0.05)
                                 for _ in A])
    W2 = torch.nn.ParameterList([torch.nn.Parameter(torch.randn(dim, dim, device=dev) * 0.05)
                                 for _ in A])
    gate = torch.nn.Parameter(torch.zeros(len(A), device=dev))
    opt = torch.optim.Adam([X, gate] + list(W1) + list(W2), lr=LR)
    rng = np.random.default_rng(seed)

    def forward():
        """Two propagation steps per network, then the learned fusion of the per-network features."""
        hs = []
        for a, w1, w2 in zip(A, W1, W2):
            h = torch.relu(torch.sparse.mm(a, X @ w1))
            hs.append(torch.sparse.mm(a, h @ w2))
        w = torch.softmax(gate, 0)
        return sum(wi * h for wi, h in zip(w, hs))

    for ep in range(epochs):
        b = torch.as_tensor(rng.choice(n, size=min(BATCH, n), replace=False), device=dev)
        Z = forward()
        Zb = Z[b]
        pred = Zb @ Zb.T
        loss = 0.0
        bi = b.detach().cpu().numpy()
        for t in T:
            tgt = torch.as_tensor(np.asarray(t[np.ix_(bi, bi)], np.float32) * float(n), device=dev)
            loss = loss + torch.nn.functional.mse_loss(pred, tgt)
        opt.zero_grad()
        loss.backward()
        opt.step()
        if log and ep % 50 == 0:
            log(f"  bionic epoch {ep}: loss {float(loss):.4f}")
    with torch.no_grad():
        Z = forward().detach().cpu().numpy().astype(np.float64)
    return Z
