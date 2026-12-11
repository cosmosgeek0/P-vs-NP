# P vs NP

## Low-weight masks and quartic access models

[Coherent masks for low-weight Boolean source traces (PDF)](coherent_source_masks.pdf) · [TeX](coherent_source_masks.tex). A construction retains a circuit-size lower bound after specified labels are deleted. The paper examines which restriction arguments survive the change of domain.

[Access-model bounds for quartic Boolean truncation (PDF)](quartic_access_models.pdf) · [TeX](quartic_access_models.tex). The paper relates derivative queries to a covering problem and gives linear-state bounds for prescribed streaming models. [Check the examples](check_access_models.py) · [Recorded results](access_model_checks.json).

**Exact source restrictions.** Gate deletion and guard constructions calibrate the source boundary. Affine hyperplanes allow consistent local witnesses to be glued; a counting construction gives a converse below half the variables. [Read the PDF](exact_source_restrictions.pdf) · [LaTeX](exact_source_restrictions.tex).

**Conditional exact trace recognition.** A short decision kernel and paid indexing give an explicit size bound for the stated source budget under the hypothesis NP ⊆ P/poly. [Read the PDF](exact_trace_recognition.pdf) · [LaTeX](exact_trace_recognition.tex).

**An exact minimum-separator example.** For a specified three-variable promise the optimum is five gates, the symmetric optimum is six, and each exact endpoint indicator requires at least seven. [Read the PDF](minimum_separator_structure.pdf) · [LaTeX](minimum_separator_structure.tex).

**Obstructions to amplifying partial-source bounds.** Explicit guard, filler and shared-output examples show which completion and gate-accounting steps fail. [Read the PDF](partial_source_amplification_obstructions.pdf) · [LaTeX](partial_source_amplification_obstructions.tex).

**Source distributions and black-box reuse.** Explicit distinguishers and visitation identities separate statistical properties of generated circuits from recognition of their full range. [Read the PDF](source_laws_and_black_box_reuse.pdf) · [LaTeX](source_laws_and_black_box_reuse.tex).

**Trace interfaces and representation costs.** Query, streaming-state and storage-access arguments identify the cost of converting between value, coefficient and program interfaces. [Read the PDF](trace_interfaces_and_representation_limits.pdf) · [LaTeX](trace_interfaces_and_representation_limits.tex).

## Circuit recognition and source traces

[Exact Boolean circuit completion on weighted downsets (PDF)](weighted_completion.pdf) · [TeX](weighted_completion.tex). Reconstruction at the tree boundary and with one additional gate.

[Optimal graph-domain extensions and cofactor profiles (PDF)](optimal-graph-domain-completions.pdf) · [TeX](optimal-graph-domain-completions.tex). Small counterexamples identify which ways of completing a partial circuit preserve its optimum.

[Affine flats and edit geometry of Boolean source traces (PDF)](trace_geometry.pdf) · [TeX](trace_geometry.tex). Dimension and edit-distance bounds for the coefficient traces of bounded-size circuits.

[Addressing low-weight traces and counting sources (PDF)](low-weight-traces-and-source-entropy.pdf) · [TeX](low-weight-traces-and-source-entropy.tex). Gate costs of addressing low-weight inputs and the resulting entropy bounds.

## Lower-bound methods and their limits

[Affine certificates and shared nonnegative factorizations (PDF)](affine_certificates.pdf) · [TeX](affine_certificates.tex). Explicit families separate the cost of two ways of representing a promise.

[Truth-query bounds for code-valued retractions (PDF)](query-bounds-for-code-retractions.pdf) · [TeX](query-bounds-for-code-retractions.tex). Aggregate query lower bounds for maps required to return a globally consistent codeword.

[Limits of restriction shrinkage and circuit amplification (PDF)](restriction-and-amortization-obstructions.pdf) · [TeX](restriction-and-amortization-obstructions.tex). Constructions and their gate costs identify assumptions under which a proposed amplification fails.

[Sampled certificates for quartic Boolean circuit minimization (PDF)](quartic_sampling.pdf) · [TeX](quartic_sampling.tex). Local-correction bounds and the quantifiers needed for the hitting-set implication.

## Alternating forms and matching tensors

[Contraction tests for characteristic-two four-forms (PDF)](alternating-four-form-tests.pdf) · [TeX](alternating-four-form-tests.tex). Base-field witnesses, divided-square tests and the limits of using them to test Boolean circuit size.

[Matching-deletion tensors in characteristic two (PDF)](matching_signatures.pdf) · [TeX](matching_signatures.tex). A normal form and rank bounds for full tensors, with an explicit limitation after quartic projection.

[Supporting finite checks and their recorded outputs](source-trace-verification.zip).

## Related manuscripts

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
