# 111 Co-clustering across all clusterings, with a permutation null
Einar 2026-12-04 (GRA8 is host-facing but outside the host-facing cluster): add "co-clustering across all clusterings"; "is this calculated by permutation?"; "is 1,000 shuffles enough … I'd like to do 200,000".
Design: observed = mean over the 905 clusterings of the share of a category's other members in the gene's cluster; null = the same with the category reshuffled (same size, same random set in every clustering); adaptive permutations 1k → 200k for pairs still significant; fold, p, BH q; shown per label on the gene card and in the app.
STATE: agent building parascape/cocluster.py (pilot, then sched P3). GRA8: with ≥50 % of host-facing in 304 / 663 clusterings where clustered.

STATE 2026-12-04: parascape/cocluster.py + tests (be958936); adaptive Besag-Clifford to 200,000 shuffles, shared seeded blocks; host-facing + hyperLOPIT computed, the rest queued (sched 5931, ~3 h). GRA8 host-facing: 44 % of 663 clusterings, chance 31 %, 1.42x, p 5e-6, q 1.8e-4.
Einar 2026-12-04: display rule on the gene card = FDR <= 5 % AND >= 1.5x chance (values below shown greyed with their numbers; every value kept in the data).
TO DO: gene card section "Co-clustering across all clusterings" per label; same in the app.

STATE 2026-12-05 11:55: full cocluster run DONE outside sched (capped unit, 12,344 s), every label category incl. GO process by orthology -> /media/carruthers/mnt2/parascape/network_browser/cocluster/*.json.gz. NEXT: gene card section (FDR <= 5 % and >= 1.5x chance) - agent dispatched.

STATE 2026-12-05: gene card section built: scripts/site/build_cocluster_site.py -> site-src protected/parascape-network/assets/sealed/cocluster.json.gz (1.9 MB, 7,687 genes, q<=0.05 enriched rows); shown when q<=5 % and >=1.5x, others greyed in a folded list. GRA8 host-facing (1.42x) is greyed per the rule. TO DO: same in the app.
