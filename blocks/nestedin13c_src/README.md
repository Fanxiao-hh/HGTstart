# nestedin13c 3.0.0-native-root-direction

The native execution order is: parse once → root → discover query-centred nested candidates → assess direction → compute AI/hU/hBL. Taxonomy and BLAST maps are shared within a process; there is no Python tree reassessment for native outputs.

Build with `make` (C11, libc, libm, pthread; macOS and Linux). `make test_phylo` builds a diagnostic rooting/direction driver. HGTstart carries this source under `blocks/nestedin13c_src` and uses the prebuilt binary under `vendor/mac` or `vendor/linux`.

## Rooting

Default: `--root-method mad --root-window 0.05`. MAD minimizes the root-ancestor deviation described by Tria, Landan & Dagan (2017), https://doi.org/10.1038/s41559-017-0193. This is an independent C implementation of the published objective. No author code is distributed.

For tips i,j and their MRCA under candidate root r, the pair deviation is `(d(MRCA,i)-d(MRCA,j))/d(i,j)`. The objective is the root mean square over effective tip pairs. For each edge, the contribution from pairs crossing the edge is quadratic in root offset; its analytic optimum is clipped to the edge. All other pairs contribute a constant on that edge. Zero-distance duplicate tips are counted once for rooting, and vertex roots shared by incident edges are deduplicated. Original gene leaves and pair distances remain available for metrics.

The best root is exported for display. Every distinct root with AD ≤ best_AD × (1 + window) + 1e-12 is evaluated for direction. The 5% default is a **sensitivity setting**, not a confidence interval or likelihood-ratio cutoff. Setting the window to 0 retains numerical best-root ties.

`--root-method outgroup --root-outgroup labels.txt` requires a nonempty, proper, monophyletic set of exact leaf names, one per line. All listed names must be present in each tree; a missing/nonmonophyletic outgroup yields `outgroup_unavailable`, never a confident fallback. The rooting outgroup is independently specified: candidate `-don`, `-opt`, `-ign` and the complement of a nested clade do not define it.

`--root-method none` tests all distinct edge rootings as a topology sensitivity analysis. Missing branch lengths and all-zero distance trees also produce explicit unresolved root status. No positive lengths, node dates, or binary resolutions of polytomies are invented. Negative/nonfinite lengths, duplicate leaf labels, malformed trees, or trees exceeding 2,048 vertices cause an error exit; they are not silently counted as no HGT.

## Candidate discovery and direction

Rooting happens first. Candidate discovery still examines query-centred **unrooted edge splits**, so choosing a display root cannot itself create or remove a nested candidate. Leaf membership is taken directly from the parsed graph, including names with spaces/commas. Numeric support values in 0–1 or 0–100 and paired support labels are recognized. An artificial degree-two Newick root is suppressed, preserving the sum of its incident lengths and the more conservative reported split support.

For each candidate, the query plus allowed host leaves define a query-lineage LCA in local NCBI taxonomy; candidate partner leaves define a partner LCA. Merged IDs are canonicalized before lineage traversal. Overlapping boundaries or missing taxonomy remain unresolved. NCBI multifurcations are never arbitrarily resolved, and taxonomy depth/age is never used as a directional clock.

For each retained root, weak/missing-support and zero-length internal edges are contracted for direction assessment. Direction support uses `-cut` normalized to percent; when `-cut` is 0, direction assessment conservatively uses 70 (candidate screening retains its original cutoff). A pure query lineage nested among several partner components supports `asReceptor`; a pure partner lineage nested among several query-lineage components supports `asDonor`. The background must have at least two distinct taxids occurring in separate pure components, without a third lineage inside the joint MRCA. Reciprocal monophyly and unresolved polytomies do not determine direction.

Copies in a pure clade count as one component. A repeated taxid across components cannot provide independent background evidence; unrelated copies elsewhere do not automatically reject the whole gene tree. Gene leaves are retained for AI/hU/hBL.

This is **conditional rooted nesting**, identified as `native-rooted-nesting-v1`. It is not a duplication–transfer–loss reconciliation, posterior model, or proof of an HGT event. Duplication/loss, ILS, unsampled/extinct taxa, alignment errors, gene-tree uncertainty and taxonomy error can explain some patterns. Roles describe the query lineage, not proof that the sampled query protein itself was the historical donor. No calendar date of transfer is inferred.

## Direction score and output

`DirectionScore = max(ReceptorVotes, DonorVotes) / RootScenarios` (0–1). Uninformative roots remain in the denominator. It measures stability within the selected root scenarios and current gene tree. It is not P(direction), not a bootstrap proportion over alignments, and not a p-value. `DirectionPreference` names the leading direction for unresolved rows. A role is assigned only if **every** evaluated root gives that same direction; otherwise it is `unresolved`.

`DirectionPvalue = NA`: no defined null-hypothesis test has been run. For example, score 1 with 1/1 informative root is conditional agreement under one selected root, not statistical certainty.

Raw `HGT_<stem>.info.txt` retains its 12 columns. `HGT_<stem>.info.txt.native.tsv` carries the exact raw record plus metadata, avoiding collisions between donor runs sharing a gene and NodeLevel. Appends are serialized by a file lock. C writes accepted original `.treefile` copies and `.rooted.nwk` / `.roots.nwk` into its candidate directory. The first root file is a display representative, while the second contains all evaluated root scenarios in the order referenced by `RootVoteDetails` (root_index:edge_index:offset:AD:vote). Edge indices refer to the parsed input; the alternatives themselves make the topology auditable.

The final `HGT_final_info.txt` inserts `DirectionScore` and `DirectionPvalue` immediately after `Role`. Additional fields include root counts, informative counts, votes, MAD/window, direction cutoff, reasons, taxids and evidence paths. Report consumers resolve columns by header name. All candidate levels stay in the native evidence; the summary selects the broadest accepted candidate (smallest NodeLevel) deterministically. Opposite assigned directions across candidates force the final gene summary to unresolved. Original raw metrics and per-candidate evidence are retained.

AI/hU/hBL remain query-relative comparisons; reversing Role does not swap metric groups. Distances come from the actual branch-length graph. Missing observations yield NA rather than invented zero differences or 100-unit distances. Timeline fields contain only exact LCA annotations, never parent/child averages. Those ages are taxonomic annotations, not dates of transfer.

## Compatibility

Legacy results without native evidence may still use the older Python screening method during `--annotate-only`. Native results require a complete matching sidecar; incomplete/mismatched metadata fails visibly rather than invoking a second model. To use native rooting/direction on an old result, rerun step 3 with the new binary. Root options are forwarded through all four HGTstart callers.

Source and test fixtures are supplied; use `python -m unittest discover -s tests -p 'test_*direction.py'` from the HGTstart folder for Python/native integration regressions. The compiled tree parser/rooter has additionally been checked using ASan/UBSan, alternate root serializations, reference MAD objectives, and real trees. These checks establish software consistency, not calibrated biological accuracy.
