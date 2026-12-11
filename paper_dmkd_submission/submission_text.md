# DMKD submission details (plain text)

## Article type
Regular Paper

## Title
How far from optimal are correlation clusterings of large networks? Certified lower bounds at scale

## Abstract
Correlation clustering partitions a network's vertices to minimise misclassified pairs. Practitioners run heuristics on large networks but typically cannot tell how far they are from optimal. Exact solvers stop at a few hundred vertices, and packings of bad triangles leave gaps of 17% to 90%. We compute lower bounds for networks with up to 1.1 million vertices. The bounds come from a local search for packings of induced stars on the distance-two support of the linear programming (LP) relaxation, refined by an anytime dual ascent. The star search reimplements the star-packing heuristic of the KaPoCE branch-and-bound solver on sparse data; it is not a better heuristic. Independent exact checks verify the certificates. All 27 graphs of our study from the Stanford Network Analysis Project (SNAP) have checked bounds. On the 23 SNAP graphs with an archived clustering, the bounds certify that the clustering exceeds the optimum by at most 0.22% to 20.9%, depending on the graph (median 3.1%). On the exact track of the Parameterized Algorithms and Computational Experiments (PACE) 2021 challenge, the search proves optimality on 83 of 173 instances under its stopping rule, against 79 for its root bound; longer runs account for the larger count. Where the dense branch-and-bound code runs, its root bound exceeds ours on 2 of 7 graphs by at most 0.42%. The largest certified gap, on web-NotreDame, is an upper bound on the distance from optimal and is partly a matter of budget: a longer run raises its lower bound by up to 5.4%.

## Keywords (6)
correlation clustering; cluster editing; lower bounds; certificates; large networks; community detection

## Author
Quang-Vinh Dang (corresponding), British University Vietnam, Hung Yen, Vietnam; vinh.dq4@buv.edu.vn; ORCID 0000-0002-3877-8024

## Files to upload
1. manuscript_latex.zip (LaTeX source with figures/ and tables/, sn-jnl.cls, sn-basic.bst, main.bbl; 56 pages)
2. manuscript.pdf
3. cover_letter.pdf

## Portal fields
- Funding: No funding was received for conducting this study.
- Competing interests: The author has no relevant financial or non-financial interests to disclose.
- Author contribution: single author.
