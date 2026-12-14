# Colouring the plane: state of the literature (14 December 2026)

The question: how many colours do you need so that no two points of the plane exactly 1 apart share a colour? Call the answer χ(ℝ²). By de Bruijn and Erdős (1951) it equals the largest chromatic number of any *finite* unit-distance graph, so the problem reduces to finding (or ruling out) finite point sets.

## Where the bounds stand

| Bound | Value | Source | Status |
|---|---|---|---|
| Lower, peer reviewed | 5 | de Grey 2018 (1581-vertex graph) | Accepted |
| Lower, claimed | 6 | OpenAI, "The Euclidean plane is not five-colorable" (dated 23 Sep 2026, released 6 Oct 2026) | Not peer reviewed. Comes with OpenAI's own Lean formalisation. Heule and Przybocki (Nov 2026) cite it as proved and MathWorld reports it. I found no independent expert check and no published criticism. |
| Upper | 7 | Hexagon tiling (Isbell 1950) | Unchanged for 76 years |

**The OpenAI claim.** It is non-constructive. It reportedly works by transferring any ordinary colouring to a "weak measurable" colouring, where analytic tools give stronger bounds. If it is right then a finite 6-chromatic unit-distance graph must exist, but **nobody has found one**. Heule and Przybocki say so explicitly.

**James Davies (arXiv 2610.12301, 8 Oct 2026)** independently proved that ordinary and measurable chromatic numbers agree in dimensions 4 and up. He hopes the method extends to the plane and *conjectures χ(ℝ²) = 6*. He posted early because of the OpenAI release. He doesn't comment on whether OpenAI's proof is correct.

## The race for the smallest 5-chromatic graph

Stuck at 509 vertices (Parts 2020) for six years, then a burst in the last four weeks:

| Vertices | Who | Date |
|---|---|---|
| 1581 | de Grey | Apr 2018 |
| 553, 529, 517 | Heule (Polymath16) | 2018 to 2019 |
| 509 | Parts | 2020 |
| 449 | Heule and Przybocki (arXiv 2611.28518) | 21 Nov 2026 |
| 448 | Pegg and Silva Filho | 27 Nov 2026 |
| **440** | Erik deNeve (smallest publicly reported) | 27 Nov 2026 |
| 447, 446, 445 | Silva Filho and Pegg (certified) | 2 to 9 Dec 2026 |

What changed: every older record was built by gluing copies of the Moser spindle. The new wave (Haugland, arXiv 2608.04542, Aug 2026) instead uses only the 168 edge directions of a 21-vertex, sevenfold-symmetric graph H₂₁ (a heptagon plus two heptagrams). All coordinates lie in the cyclotomic field ℚ(e^{2πi/21}), which cannot contain a Moser spindle at all.

### How the 449 graph was built (reproducible recipe)

From Heule and Przybocki, with code at github.com/bprzybocki/G449:

1. **Directions.** D = the 84 unit vectors of H₂₁ plus their mirror images.
2. **Seed.** Two heptagrams (14 points, 21 edges).
3. **Greedy growth.** At each step, among all points x = p + d (p already in the set, d in D), add every x that hits the maximum number of existing points at unit distance. Sevenfold symmetry is kept automatically. Step 17 (806 points) is the first 5-chromatic graph. They grew to step 27 (1233 points) to have room to prune.
4. **Pruning.** Run CaDiCaL to prove "not 4-colourable", trim the proof with drat-trim, see which vertices the proof used (the UNSAT core). Repeat many times. Keep rotation orbits that appear often, then remove orbits one at a time while the graph stays 5-chromatic. Mix and match orbits across candidates.
5. **Verification.** Exact integer arithmetic for unit distances (coordinates as ¹⁄₄₉ Σ cⱼ ξʲ, ξ = e^{iπ/21}). SAT encoding with triangle "clique hints". Symmetry breaking on the centre's seven neighbours (six cases). About 2.3 hours of CaDiCaL on an Apple M2 Pro. Proof checked end to end in LSR format.

deNeve got to 440 by "vertex exchanges" starting from Shukla's 557-vertex graph: swap seven-point orbits, then individual points. All the newest records share a 50-point core (two "Pegg Fano" graphs sharing a centre and seven points).

## Other recent results

- **Forbidden interval.** If you forbid all distances in [1−ε, 1+ε] the answer is exactly 7 (Voronov, arXiv 2304.10163, conjectured by Exoo 2004).
- **Map-type colourings.** If colour regions are polygons (or similar nice maps) you need 7 (Sokolov and Voronov, arXiv 2502.01958).
- **Fractional chromatic number.** At least 4 (Matolcsi, Ruzsa, Varga and Zsámboki, arXiv 2311.10069).
- **Near-6-colourings.** Pritikin and later Parts 6-coloured all but a tiny fraction of the plane, so any 7-chromatic graph needs thousands of vertices (about 6200 to 7000, per Spiegel's 2024 slides; I couldn't open the slides to confirm the numbers).
- **Restricted variants, Nov 2026.**
  - 5-chromatic graphs inside small disks (Shukla, arXiv 2611.06269).
  - A 43-vertex 4-chromatic graph with no short cycles (Shukla, arXiv 2611.10735).
  - Polygon norms with 14 to 24 sides need at least 5 colours (Wong, arXiv 2611.35035).
  - Typical norms need at most 2d colours in d dimensions (Alon, Bucić and Davies, arXiv 2609.36220).
- **Polymath16** is still active. Its 18th thread (Jan 2026, Dustin Mixon's blog) has a new conjecture and is where deNeve announced G440.

## Promising leads

1. **The first explicit 6-chromatic unit-distance graph.** If OpenAI is right, one exists, and finding it would be a landmark. Nobody has a plan for it. It is probably enormous, and 5-colouring checks are far harder for SAT solvers than 4-colouring ones. A moonshot.
2. **Shrinking the 5-chromatic record below 440.** A clear target with a public recipe, but the field is crowded right now. Heule, Pegg, Silva Filho and deNeve are posting improvements every few days.
3. **Field planes ℚ(√n)².** Davies notes these are 4-colourable unless n ≡ 47, 143 or 167 (mod 168), and asks whether those remaining planes contain a 5-chromatic unit-distance graph, or are 6-colourable. It's a narrow, concrete question that is much less crowded and suits the same grow-then-SAT pipeline. Smallest case is ℚ(√47)².
4. **Other direction sets and seeds.** The H₂₁ idea is three months old. Other cyclotomic fields (other n-fold symmetries) or other seeds may be largely unexplored. They could feed 2 or 3.
5. **Restricted variants.** Disk radius, girth, other polygon norms: smaller communities, where a modest computation can set a record.

## Sources

- Heule and Przybocki, From two heptagrams to a 449-vertex 5-chromatic unit-distance graph: https://arxiv.org/abs/2611.28518
- MathWorld, Hadwiger-Nelson Problem: https://mathworld.wolfram.com/Hadwiger-NelsonProblem.html
- MathWorld, deNeve Graphs: https://mathworld.wolfram.com/deNeveGraphs.html
- MathWorld, Pegg-Filho Graphs: https://mathworld.wolfram.com/Pegg-FilhoGraphs.html
- Davies, Measurable obstructions for unmeasurable colourings: https://arxiv.org/abs/2610.12301
- Haugland, A Moser-spindle-free 5-chromatic unit distance graph on 2131 vertices: https://arxiv.org/abs/2608.04542
- Shukla, Small 5-chromatic unit-distance graphs in disks: https://arxiv.org/abs/2611.06269
- Shukla, A 43-vertex 4-chromatic unit-distance graph with girth 5: https://arxiv.org/abs/2611.10735
- Wong, Minkowski plane with regular 14- to 24-gon unit ball: https://arxiv.org/abs/2611.35035
- Voronov, Forbidden interval of distances: https://arxiv.org/abs/2304.10163
- Sokolov and Voronov, Map-type colourings: https://arxiv.org/abs/2502.01958
- Matolcsi et al., Fractional chromatic number at least 4: https://arxiv.org/abs/2311.10069
- Alon, Bucić and Davies, Typical norms: https://arxiv.org/abs/2609.36220
- Xie, survey of OpenAI's October 2026 release: https://arxiv.org/abs/2610.17090
- Polymath16, 18th thread: https://dustingmixon.wordpress.com/2026/01/17/polymath16-eighteenth-thread-back-with-a-new-conjecture/
