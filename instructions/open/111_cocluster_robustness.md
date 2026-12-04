# 111 Co-clustering across all clusterings, with a permutation null
Einar 2026-12-04 (GRA8 is host-facing but outside the host-facing cluster): add "co-clustering across all clusterings"; "is this calculated by permutation?"; "is 1,000 shuffles enough … I'd like to do 200,000".
Design: observed = mean over the 905 clusterings of the share of a category's other members in the gene's cluster; null = the same with the category reshuffled (same size, same random set in every clustering); adaptive permutations 1k → 200k for pairs still significant; fold, p, BH q; shown per label on the gene card and in the app.
STATE: agent building parascape/cocluster.py (pilot, then sched P3). GRA8: with ≥50 % of host-facing in 304 / 663 clusterings where clustered.
