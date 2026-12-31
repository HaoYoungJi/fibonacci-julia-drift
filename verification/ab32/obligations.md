# Proof obligations for the canonical degree 32 model

Coverage records what is supplied in this supplement. Analytic arguments remain subject to independent mathematical review.

| Result | Assumptions | Dependencies | Obligation | Coverage | Risk | Action |
|---|---|---|---|---|---|---|
| Inverse solution | Canonical sign and exponent, 32nd root | Appendix A, Buff | Turn local fixed point into the canonical anti-Herglotz inverse | covered | Equating an approximation with the canonical map | Read A.1–A.2 with checkmap.py |
| Inverse branches | Actual endpoints off the null boundaries | Section 2 | Exclude exactly the one principal sheet when required | covered | Including a deleted lift of a point in the lateral source | Use injectivity on the lateral component |
| Contraction | Every allowed label, every marked cell, all j | Appendix A.3, verifycells.py | Include inverse enclosures and sum the infinite tail | covered | Rounding and omitted angular cuts | Run both numerical stages |
| Entire-domain coverage | Canonical proper domains, regular itineraries | Section 3, Buff Lemmas 6–8 | Show backward density of the seed, with the correct labels | covered | Contact with the second hole for a block of length parameter 1 | Use the strict enlargement from R-star to R-zero |
| Maximum over the future | Nonnegative weighted density and row inequality | Section 4 | Integrability, strict negativity and the negative event | covered | Substituting an invariant measure for ordinary area | Integrate the one-step inequality and use the geometric initial law |
| Ratio | Unconditional excursions, every N | Sections 4–5, excursions.py | Use common Y and the excess integral before dividing | covered | Dividing independently rounded bounds gives a weaker estimate | Reproduce all scalar inequalities |
| Drift corollary | An absolutely continuous invariant probability with integrable r | Section 5 | Bound the limsup and integrate the ergodic limit | covered | Assuming ergodicity or asserting existence without proof | Keep existence separate |
| Transfer to a polynomial | A separate choice of polynomial-like restriction | Main research draft | Compare the polynomial and canonical filled sets | missing | Extending this calculation beyond its scope | No polynomial transfer claim in this supplement |
