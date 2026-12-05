# Paper: A Conditional Mass-Gap Theorem for the Plaquette Channel

**Status.** Draft, 30 November 2026. 24 pages. This is a *conditional*
theorem: it proves the plaquette-channel mass gap for four-dimensional pure
$\mathrm{SU}(2)$ Wilson lattice gauge theory assuming five explicitly stated
hypotheses. It also contains an unconditional strong-coupling theorem for
$\beta<1/9$. **It is not a proof of the Clay problem.**

**Files.**
- `main.tex` — LaTeX source (v2 visual style: navy/amber palette, coloured
  theorem and hypothesis boxes, two-column contents, running heads).
- `figures-c2.tex` — six explanatory vector figures: proof architecture,
  scale function, block-spin flow, hypothesis graph, quantifier ladder,
  and the forbidden spectral interval (plus the recoloured $(\beta,L)$
  plane in `main.tex`).
- `main.pdf` — compiled paper (24 pages).

**Build.**
```powershell
cd docs/paper-c2-conditional
pdflatex main.tex
pdflatex main.tex
```

**Contents.**
1. Introduction and relation to the literature (Osterwalder–Seiler,
   Shen–Zhu–Zhu, Bakry–Émery, Balaban).
2. The lattice model, transfer matrix, plaquette channel and its
   Källén–Lehmann measure.
3. The five hypotheses (H1)–(H5): no fixed point of the projected flow,
   continuity, one-sidedness of the exact flow, low-energy operator
   matching, Symanzik matching. Four are independent inputs; (H2) is the
   continuity companion of (H1), and (H4) is a conjunct of (H5).
4. The conditional theorem: for all $\beta\ge\beta_0$ and
   $L\ge L_0(\beta)$,
   $\nu_{\beta,L}([0,c\,a(\beta)])=0$ and
   $m_L(\beta)\ge c\,a(\beta)$, with
   $a(\beta)=\Lambda^{-1}e^{-\gamma^*\beta}\beta^{q}$,
   $\gamma^*=3\pi^2/11$, $q=51/121$, and $c$ independent of $\beta,L$.
5. Proof: three regions (strong coupling, conditional rate, finite head),
   flow descent, stability at the anchor, transport, unit conversion.
6. Unconditional theorem: for $0<\beta<1/9$,
   $m_L(\beta)\ge c_0(1-9\beta)$; the proof uses the corrected neighbour
   count $N_{\mathrm{adj}}=18$ (not $15$), Künsch decay, and spectral
   inversion. In Wilson normalisation $1/9$ is $4/3$ times the
   Shen–Zhu–Zhu radius $1/12$.
7. Four-model acid test and a status ledger.

**What is not proved.** (H1)–(H4) are open; (H5) is assumed as the standard
Symanzik matching. No continuum limit is constructed. The Clay problem is
not addressed.

**Companion notes.** The proof imports the technical lemmas from
`docs/C2BLK-3-ABSOLUTE.md`, `docs/C2BLK-5.md`,
`docs/GAMMA-3-NC-EXACT-FLOW-AND-UK.md`, `docs/C2E3-13.md`,
`docs/AUDIT-CF407-NADJ.md`, `docs/NTA-15-M2C-NARROW-WINDOW-UPPER.md`, and
`docs/CF430-SPECTRAL-MEASURE-AND-SUM-RULE.md`.
