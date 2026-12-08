# LESSONS

- When a request is ambiguous and one reading would displace approved images
  (`IMAGE_OVERRIDES` — the clayworth/lean canonical set, including the
  hot-linked `lean/named_graphs/`), ASK before rebuilding the catalogue.
  Never let new renders silently outrank `IMAGE_OVERRIDES`.
- Page names hide identities: the `auto-gh22` catalogue page shows
  `langer-63v.jpg`, and `auto-psl2_13` shows `zhou3-F182A.jpg`. "Langer" and
  "zhou" live behind override mappings — check `IMAGE_OVERRIDES` in
  `src/make_catalogue.py` before concluding what an image change will affect.
- `draw_graph.py --style dmt` output is NOT the canonical dmt style and never
  goes into the catalogue. Canonical: `clayworth/generate_named_graphs.py`;
  langer/zhou come from `clayworth/draw_langer.py` / `draw_zhou_quotient.py`.
- This shell is zsh: unquoted `$var` does not word-split. Build CLI flag
  lists with arrays or write flags literally.
- NEVER use LaTeX markup in chat/terminal replies — no `$...$`, `\frac`,
  `\sum`, `\boxed`, `\begin{...}`, `\gamma`. Robin reads plain terminal text.
  Use unicode math only (γ, λ, π, Σ, ∈, ⊕, ℂ, →, ⁻¹, subscripts) with `^`/`_`
  as plain ASCII where needed. LaTeX is ONLY for `.tex` files. This applies
  even mid-derivation when the maths gets heavy — that is exactly when the slip
  happens.
- Do NOT consolidate a multi-claim synthesis from a quick section-skim before
  computationally verifying each claim. In the planar/ sigma work I wrote
  "Burge = Petrov's Model II (vertical strips)" into HANDOVER/NOTE/memory from a
  fast read of §6; it was wrong (Model II still gives RSK — Petrov's own RSK
  derivation uses the Model II weights). The oracle protocol (verify by going to
  the basement) caught it next turn, but only after it was written down. Rule:
  a named structural claim ("X is Y") goes into a handover only after a
  reproducible check, or explicitly flagged "(conjectural, unverified)".
