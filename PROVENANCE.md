# Provenance

Paper: "The Merle-Raphaël Spectral Property beyond dimension ten: a sharp repair and the count of nonradial obstructions", author Michaël Perreault. Dates are local time (UTC-5).

## Timeline

| Date | Step | Commit |
|---|---|---|
| 2026-12-23 | An anonymous preprint proves the threshold 10 for all functions (10.5281/zenodo.25575538). It also shows that at least (d-1)(d+2)/2 extra conditions are needed in degree two. | |
| 2026-12-24 | The previous paper of this series proves the thresholds 10 (all functions) and 12 (radial functions) (10.5281/zenodo.25619369, which always leads to the latest version; the version used here is 1.0.1, 10.5281/zenodo.25619397). | |
| 2026-12-25 | The original plan, a full Spectral Property for dimensions 2 to 12, is dropped: the statement is known for d <= 10 and false for d = 11 and 12. The question is changed to what must be added. | |
| 2026-12-25 | Repair in dimensions 11 and 12 certified; count of the obstructions in high dimension proved by hand. | the commit that adds this folder |
| 2026-12-25 | Paper, introduction, figures and records. | the commit that adds this folder |
| 2026-12-25 | Review round 1, an independent audit by an AI model: 1 major and 6 minor points, all fixed. The certificate, the damaged versions and the cross-check were run again. | the commit that adds the response |
| 2026-12-25 | Review round 2, by a different AI model: the fixes of round 1 confirmed, no new points. | the commit that adds the review |
| 2026-12-25 | Audit of residual risks: printed digits, paired controls for the damaged versions, scan at the edges of the hypotheses. One printed digit corrected, u(0) for d = 11 (`results/residual_risk_audit_2026-12-25.txt`). | the commit that adds the audit |

## State of the checks

- The certificate was compiled at -O0 and -O2; the outputs are identical in every byte (`results/build_record.txt`).
- Since review round 1, delta = p/q enters the certificate as an interval containing it, and printed end points are rounded outward.
- A separate multiple-precision program recomputed 18 quantities per dimension; all lie strictly within the printed intervals, with no rounding slack (`results/crosscheck_mpmath.txt`).
- Eight damaged versions of the program or its input were all caught, each at its own named check, while the undamaged control certified (`results/sabotage.txt`).
- The hand constants, u(0) and K(alpha,1) were recomputed and matched to the text, and the tables were compared with the outputs (`code/check_numbers.py`). The other rows of Table 3 are recomputed by `code/crosscheck_mpmath.py`, and the values of mu and the profiles in Table 1 by `code/boundary_scan.py`. Also, the statements were sampled at the edges of their hypotheses (`code/boundary_scan.py`). The scan uses floating-point numbers and is evidence, not proof. Both are summarised in `results/residual_risk_audit_2026-12-25.txt`.
- One further control, a wrong weight in the gradient condition, was removed because it was badly chosen. The certificate cannot know which weight was intended. The multiple-precision program builds the weights separately and guards against this error.
- Independent AI review rounds confirmed the proofs and the fixes of round 1.
- Not done: review by a human referee, a formal proof, a second compiler, approval of the final statements by the author.
- `SHA256SUMS` lists the checksums of the files in this folder.

## Authorship

- Named author: Michaël Perreault, ORCID 0009-0003-0017-7658.
- AI tools were used under the author's direction, as described in the paper. None of them is a named author.
- Prior work by others is cited in the paper.
- `code/ivtm.h` is taken unchanged from the previous paper of the series.
