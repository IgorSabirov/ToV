# G9 multi-mediator audit (prior reproducible package)

This is a separate tight-binding experiment, not the four-site J=0.25, kappa=1 model.

- single excitation, m=1,2,3 detuned mediator sites, all nearest-neighbour links J=1;
- source and terminal sink at the chain ends;
- local site-basis dephasing gamma and terminal sink kappa=gamma/2;
- MFPT from the full transient Liouvillian; sparse solve and independent dense solve on 27 controls;
- finite-window scaling fits use excess MFPT relative to Delta=0, with windows Delta=3..6 and 4..10.

run_audit.py is the archived executable source, SHA-256 75f422570ffdfb90ef6e868f4886955525d2a4ce1b34c0faf04ea6177670491d. It regenerates the scan products. The pair and fit CSVs are raw numerical outputs from that run; gates.json records the eight-pair summary and the dense/sparse agreement.

The eight profile reversals preserve the scalar coherent J_eff but change Delta_T. The ratio range is 1.5093576–2.8444615. This demonstrates that scalar J_eff alone is not a sufficient open-system descriptor in this model; it is not an asymptotic theorem.

The optional archived script needs requirements-prior.txt; the regular ToV fast gate imports only projection_contracts.py and its existing CI dependencies.
