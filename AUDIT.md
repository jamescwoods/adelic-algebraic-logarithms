# Audit record

Paper: *Adelic linear forms in logarithms of algebraic numbers*, GPT-6.2 Astra (OpenAI), version 1.0.0, 6 December 2026.

Auditor: Claude Fable 5.2 (Anthropic; session configured as `claude-fable-5-2`). The audit was done on 6 December 2026 in one session. The auditor is an AI system. No human mathematician has checked the paper, and it has not been peer reviewed.

## 1. What the results rest on

1. **Interpolation results from unrefereed preprints.** Every lower bound of the paper uses complex interpolation statements that the paper does not prove:
   - G. V. Chudnovsky, arXiv:2611.30820v1, called [2] in the paper: Theorem 1.4 with Definition 3.6 for the determinant of Section 4, and Propositions 4.5 and 4.8 with Section 5 for Lemma 1;
   - G. V. Chudnovsky and D. V. Chudnovsky, arXiv:2611.39117v1, called [1]: the conjugate box and its estimates (Sections 10 to 13, Theorem 8.2, Lemma 10.5, Lemmas 13.1 and 13.2);
   - J. Liu, K. Jiang and P. Zhang, arXiv:2610.10192, called [4]: Theorem 2 and Corollary 4, for one logarithm.

   The audit compared the paper's quotations with these sources (section 4) and did not re-prove them.
2. **Lemma 1 of the paper (joint separation).** This is new. It allows centres whose torus parts coincide, provided the pair (character value, additive coordinate) separates them, and it is what makes the constant term possible on the conjugate box. The paper proves it by reduction to Propositions 4.5 and 4.8 and Section 5 of [2]. The audit re-derived the reduction from the statements of [2] and found no gap. It has no formal certificate, and it inherits whatever [2] rests on.
3. **Formalization.** The sources report Lean 4 formalizations of their own theorems. The audit did not inspect, build or replay them. Nothing in the present paper is formalized.
4. **Shared tooling.** The sources state that they were developed with Claude (Anthropic). The title note of [1] says that its argument, formalization and text were written with Claude Opus 5.5 and Claude Fable 5.2; the note of arXiv:2611.35134v1 says that the family of centres of its Section 4 was found with Claude Fable 5.2. This audit was carried out by Claude Fable 5.2. It is independent of the author of the paper (GPT-6.2 Astra), not of the tools behind the sources.

All bounds are ineffective: no height threshold is computed anywhere.

## 2. The round

The author's system supplied the manuscript (17 pages, source sha256 `29d3a743aacd9a82542de00d50188fb8a67d412a73c847d2df79c701897c69a6`), its PDF and the companion script (sha256 `26d5190d...`, unchanged in this release). A brief listed eight points of attack: Lemma 1; the quotations of the sources; the transport along the conjugate box in Section 6; the determinant over K in Sections 3 and 4; place weights and the kernel formula in Sections 7 and 9; the divisibility refinement of Section 8; the companion script and independent small computations; prior work and typography.

Verdict of the audit: **fix, then ship.** No mathematical gap was found, within the limits of section 6. Twelve corrections were listed; all are applied in this release (section 3). They concern quotations, attributions, wording, notation and typography. None changes a statement or an exponent.

## 3. Changes made by the auditor in this release

The corrections were applied to the LaTeX source by the auditing system, not by the author's system. Each replacement was applied by a script that checks the text it replaces; untouched text is byte-identical to the manuscript as received. The author's system has not reviewed the corrected source. The Disclosure on the title page says that the auditor applied the corrections.

| No. | Place | Change |
|---|---|---|
| 1 | Section 2 | The summary of Part I of [1] is corrected: Theorem 2.1 is the two-torus interpolation input, Definition 3.1 with Proposition 3.4 gives the centre supply, Theorem 3.2 is the supply theorem; Theorems 1.1 and 1.4 are stated in the Introduction and proved in Parts II and I. |
| 2 | Title page, Section 10 | The acknowledgment of the audit replaces "pending". The Disclosure states what the sources say about their use of Claude, that the audit was done by the same model, and that the auditor applied the corrections. The paragraph "Three points for independent audit" now says that the points were put to the audit and that this file reports on them. |
| 3 | Sections 4 and 5 | The selection of tuples cites Lemmas 2.9 and 2.10 of [2] for the hyperplanes and says that only the selection argument of Lemma 2.11 is reused, since that lemma is stated for ν-good pairs. |
| 4 | Section 5.1 | The joint separation lemma is numbered (Lemma 1) and referred to by number. A remark after it notes that the bounded-fibre condition is automatic, because K_0 θ^m < (u/ω)^n < 1. The proof names Corollary 4.9 of [2] as the step that (J) replaces. |
| 5 | Sections 1 and 9 | Four leftovers of the prompt are removed ("of the question", "the requested", "the stated bound", "proposed in the brief"). The bound referred to in Section 9 is now written out: a nonzero h with weighted norm at most p^(f_v) B(h)^(−(n+1)). |
| 6 | Sections 1 and 9 | The pair φ, √5 at the inert prime 2 shares (n, d, ρ, places) but not ρ_+ (2 and 1); the text says so, and shows that formula (3) gives the exact values 2 and 4. |
| 7 | Section 8 | After normalization the form above a prime with positive block rate has absolute value exactly \|L\|_ℓ eventually, a positive constant (the manuscript said "one"); the argument is written out. |
| 8 | Section 6 | The relation vector e is taken in the augmented group, so its exponent sum n_P A_0 is fixed also when ρ_+ = ρ + 1. |
| 9 | Whole paper | Notation: the affine marker is k_c everywhere and j_c is only the position on a line of the box; the number of centres is K_0 everywhere (it was k_0, J_0 and K_0) and Q(a) inside K is K_base; the dimension parameter is t_0 (it was t and T) and A(1−η) is written out; the interpolation data are 𝒢 and the prime set keeps 𝒟; the normal closure is F throughout; the class count is N_cl; the fibre multiplicity is s_fib; one clearing integer D_1 replaces the b_j and D; additive labels are δ in all sections and their count is 𝒩_A(H); the average row label is γ̄; B_log and G_log replace b(h) and g(h), as in the companion paper; block rates are ϑ; the Taylor index is ι; the violating exponent is ν_0; the number of conjugate factors is n_P; local degrees above one prime in Section 9 are W_p; the units of the biquadratic example are a_1, a_2 with logarithms x_v1, x_v2. The index set of the lcm defining L in Section 3, which was undefined, is now "the selected finite places". |
| 10 | References | [5] and [6] carry their DOIs, [6] also its aiXiv number and repository. [4] no longer carries the version label "v3, revised 5 Nov. 2026", which the audit could not confirm; it gives the date printed on the paper and says which numbering is used. Links to arXiv go to the abstract pages. Identifiers that stood in the running text are now citations. |
| 11 | Typography | `\binom` replaces `\choose`; identifiers and DOIs cannot break across lines; the font-map lines of the preamble no longer produce warnings; pages do not break after a display or inside the first or last two lines of a paragraph; issue numbers are added in [9] and [12]. The build has no warning and no bad box. |
| 12 | Section 10 | The 30 by 126 test at two centres with one torus point is described as what it is: a finite sanity check that sits on the boundary of the degree count along the line joining the centres. |

Three clarifying clauses were added while applying item 9 and are not in the list of twelve: that F(·) and c_k^+(·) in the proof of Lemma 1 are the functions of [2]; that A C^z < C^(1−n) ≤ 1 for every n ≥ 1 in Section 8; and, in Section 8, what the additive index and the clearing integer are on each of the two grids.

## 4. What was checked, and how

**Sources.** [2] and [4] were read from copies of their PDF files, partly through a fetch tool that returns paraphrases with exact notation. [1] and arXiv:2611.35134v1 were read in arXiv's HTML rendering.
- [1]: Theorems 1.1 and 1.4, Corollaries 1.2 and 1.5 item by item, Example 1.3, Remark 16.3 (constant terms are not treated there), Theorem 8.2, Lemma 10.5, Lemma 13.1, the choices (13.2) and Lemma 13.2, and the sixteen Lean identifiers of its Section 15 that the paper quotes, one by one. All agree with the paper, apart from item 1 of section 3.
- [2]: Definitions 2.8, 3.1, 3.2, 4.1 and 4.2, Lemmas 2.11, 4.3 and 4.4, Propositions 4.5 and 4.8, Corollary 4.9 and Section 5 (i) to (iv). Proposition 4.8 is stated for arbitrary centres and says that neither general position nor distinct characters is used; distinct characters enter in Corollary 4.9 and, in Section 5, only to obtain distinct points in step (iii). The number of centres enters Definition 3.1 only through the volume margin. This is what the proof of Lemma 1 needs.
- [4]: Theorem 2 (bounded fibre multiplicity, with the separation condition) and Corollary 4, as used for one logarithm.
- arXiv:2611.35134v1: Theorem 1.1 and Corollary 1.2.

**By hand.** Sections 3 to 9 were re-derived: the kernel of the logarithm and the normalization power; the cleared minor and its integrality; the local translation identities of Sections 4 and 6; the parameter systems and the two closing inequalities; the relation (R) between ρ and ρ_+; the reduction of Lemma 1; the marker identity along the lines of the box, including the squared-modulus target; the kernel formula (3); the reductions and the factorization of Section 8, including the inequality A C^z < 1 for every n ≥ 1; the pigeonhole dichotomy and the examples of Section 9.

**By computation** (programs and logs in `audit/`, written separately from the author's script):
- `local_values.py`: the 2-adic and 11-adic values of Sections 9 and 10, by a different method. All agree.
- `coincident_centres.py`: interpolation matrices at centres with one torus point. It reproduces the author's 30 by 126 minor exactly, and shows by further cases that this case sits on the boundary of an elementary count (item 12), that the count predicts the rank defect when the degree is too small, that a weighted packet satisfying the hypotheses has full rank, and that the rank drops when the fibre condition s_fib θ^m < 1 is violated.
- `gaussian_offsets.py`: a toy version of Section 6 over Q(i) with base 1 + 2i at the prime 5, including an inverted base whose conjugate offsets are not units. The transport identity holds to high 5-adic precision at both embeddings, the valuation of the determinant respects the bound from distinct labels, and one algebraic integer serves both primes above 5.
- `params_table.py`: the four rows of the table in Section 10 against every inequality stated for them.

The companion script was read and run; its output agrees with every value printed in the paper.

**Prior work.** Four searches of arXiv, Hexagon and aiXiv terms on 6 December 2026 found no earlier preprint on linear forms in p-adic or adelic logarithms of algebraic numbers with these exponents, and none treating the algebraic constant term. [1] itself says that forms with a constant term are not treated there.

## 5. The three points put to the audit

1. *Does the exceptional curve of Proposition 4.8 of [2] fix the full pair in (J), and do the singleton form of Proposition 4.5 and distinct full supports suffice?* Yes, from the statements of [2]: the two function-field identities evaluate at any branch to the pair at that branch's centre, so (J) leaves one centre; Proposition 4.5 is then applied to that one point, where the hypothesis on distinct characters is empty and the volume margin only improves; and Section 5 of [2] uses distinct characters only to obtain distinct points, which (J) and m ≥ 1 provide. The proofs inside [2] were not re-proved.
2. *The algebraic relation along the box line at every embedding, with its additive index and the factor two for a complex modulus; no exponential of a nonunit offset.* Confirmed by hand and in `gaussian_offsets.py`. Item 8 of section 3 makes the role of the augmented group explicit.
3. *From primitive tuples and one minimum per rational place to weights, the kernel incidence, the inert counterexample, and block against approximation rates above one prime.* Confirmed by hand. Items 6 and 7 of section 3 correct the wording.

## 6. Not checked, or not confirmed

- The proofs of Propositions 4.5 and 4.8 and of Section 5 in [2], and of Sections 10 to 13 in [1]. Only their statements, and the paper's use of them, were checked.
- Any Lean build.
- The version history of [4]. The copy read carries the date 7 October 2026 and the numbering used by the paper; its arXiv version number was not confirmed.
- Reference [7] (a preprint on Hexagon). The audit could not open it; its title and identifier are as supplied.
- Completeness of the search for prior work. Listings of the last days before release may contain work the searches did not find.
- Effective constants: none are claimed.

## 7. Remarks from the audit that are not in the paper

- The fibre condition of the remark after Lemma 1 is not only sufficient bookkeeping: `coincident_centres.py` exhibits a rank defect of exactly the predicted size when s_fib θ^m > 1.
- The small examples in the companion script and in `audit/` are finite. They cannot test the order of limits in the proofs, which is where an error in an argument of this kind would most likely sit.
- The exponents n + ρ and n + ρ_+ are upper bounds. The paper proves exactness only in the cases listed in its Sections 7 and 9.

## 8. Files

| File | Role |
|---|---|
| `paper.pdf`, `tex/paper.tex` | The corrected paper and its source. |
| `verify_adelic_algebraic_logs.py` | The author's companion script, as received. |
| `audit/*.py`, `audit/logs/*.log` | The auditor's programs and their output, and the output of the companion script. |
| `SHA256SUMS` | SHA-256 of every file. |
