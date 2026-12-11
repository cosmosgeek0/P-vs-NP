# P vs NP

- **An exact restriction threshold for read-once source traces.** The constructed no-instance passes every zero-restriction test on at most d + 1 original variables. The first failing restriction uses d + 2. A complementary yes-instance shows how an unobserved term can restore the read-once property. The proof specifies the coefficient representation, promise and gate budget. [Read the PDF](unique_centre_readonce.pdf) · [LaTeX](unique_centre_readonce.tex).
- **Sparse source-trace signatures and exact membership in Boolean circuit images.** The paper constructs a short linear signature for a specified set of sparse Boolean circuit traces, counts the gates needed to compute it, and identifies the remaining cost of deciding exact membership. [PDF](source_membership.pdf) · [LaTeX](source_membership.tex) · [Finite checks](source_membership_checks.py).
- **Constrained rank-one descent in binary Gram lifts of quartic forms.** An explicit family traps every sequence of nonincreasing local moves far above the optimum. Deciding whether even one strictly improving move exists is NP-complete under the conditions stated in the paper. [PDF](gram_descent.pdf) · [LaTeX](gram_descent.tex) · [Finite checks](check_gram_descent.py).
- **Recognition from partial coefficient traces and obstructions from shared Boolean circuits.** The paper gives an exact test for when partial coefficient data over the binary field admits factors on disjoint variables. It classifies a gate-count boundary where the circuit must be read-once, and constructs coefficient vectors whose observed graphs agree even though the minimum circuit sizes fall on opposite sides of the budget. [PDF](partial_coefficient_recognition_joint.pdf) · [LaTeX](partial_coefficient_recognition_joint.tex).

These manuscripts concern restricted circuit and representation problems. Unrestricted P versus NP remains outside their conclusions. The finite checks accompany the written proofs and were developed in the original research project.

The [partial-coefficient recognition replay](pnp_joint_verification_recovery.zip) contains five original branch checkers, the exact six-variable crossing fixture and a labeled reconstruction of the joint-paper checks. The original sample files were not saved. The December assembly source, seed and output have since been recovered below. The original program for the coordinator’s separate 47,096 exhaustive comparisons is available below. Extract it and run `python3 run_all.py` with assertions enabled.

## Exhaustive polynomial and cut comparisons

[Original four-variable checker](check_polynomial_cuts.py). It compares direct enumeration of products across a variable partition with the criterion in the joint manuscript. The 14,329 degree-two polynomial–cut pairs run over seven partitions. The 32,767 degree-three pairs use the designated two-by-two partition. The count excludes the zero coefficient vector. The program also checks the separate combinatorial boundary count 4,596,180,601,413,908. Run `python3 check_polynomial_cuts.py` with Python 3.10 or later and assertions enabled. These are deterministic finite tests of the stated criterion.

## Two graphs with the same spectrum and different four-clique counts

[Explicit graph data and exact checker](fixed-host-graph-check.zip). Two induced ten-vertex subgraphs of the same fourteen-vertex graph have the same characteristic polynomial and labelled degrees. One contains exactly one four-clique and the other contains none. The data and checker reconstruct the original example from its listed edges using classical Godsil–McKay switching. This tests a particular family of spectral summaries and makes no complexity lower-bound claim.

## Original December sampling procedure

[Executed source, historical output and regenerated input sets](december-assembly-checks.zip). The assembly code used seed **1041**. Its reported 4,200 partition checks come from 300 coefficient sets tested against 14 partitions each. The 1,400 shared-gate checks cover 28 generated inputs, both phases and every variable pair. The program checked the degree-two signatures; one higher-degree assertion was tautological. The archive identifies the two historical loop edits and labels the regenerated samples separately from the original command record.
