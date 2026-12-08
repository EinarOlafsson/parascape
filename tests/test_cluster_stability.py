import numpy as np
from parascape import cluster_stability as CS


def test_identical_partitions_are_perfectly_stable():
    p = np.repeat(np.arange(5), 10)
    q = np.random.default_rng(0).permutation(5)[p]          # same clusters, other ids
    s = CS.summary([p, q, p])
    assert s["ari_min"] == 1.0 and s["stable_share_mean"] == 1.0 and s["reproducible"] == [5, 5, 5]


def test_partner_jaccard_counts_partners_not_the_gene():
    a = np.array([0, 0, 0, 1, 1])
    b = np.array([0, 0, 1, 1, 1])
    j = CS.partner_jaccard(a, b)
    # gene 0: partners {1,2} vs {1} -> 1/2; gene 2: {0,1} vs {3,4} -> 0; gene 3: {4} vs {2,4} -> 1/2
    assert np.allclose(j, [0.5, 0.5, 0.0, 0.5, 0.5])


def test_split_cluster_is_not_reproducible():
    a = np.repeat([0, 1], 20)
    b = np.r_[np.zeros(10, int), np.ones(10, int), np.full(20, 2)]
    assert CS.best_match_jaccard(a, b).tolist() == [0.5, 1.0]
    assert CS.reproducible_clusters([a, b]) == [1, 1]          # the two halves match the whole at 0.5


def test_unclustered_genes_are_ignored():
    a = np.array([0, 0, -1, 1, 1])
    b = np.array([0, 0, 1, 1, 1])
    assert CS.pairwise_ari([a, b]) == [1.0]


def test_random_partitions_are_unstable():
    rng = np.random.default_rng(1)
    s = CS.summary([rng.integers(0, 10, 500) for _ in range(3)])
    assert s["ari_max"] < 0.05 and s["stable_share_mean"] < 0.05
