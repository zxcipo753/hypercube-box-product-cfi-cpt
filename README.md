# Choiceless Polynomial Time on Unordered Hypercubes and Box-Product CFI Graphs

Qian Peng (corresponding author) and Peiwei Wu. Version 1.0.0, 9 December 2026. [Read the paper](hypercube-box-product-cfi-cpt.pdf) · [LaTeX source](hypercube-box-product-cfi-cpt.tex).

Correspondence can be addressed to qianpeng@student.unimelb.edu.au. [Qian Peng’s ORCID](https://orcid.org/0009-0009-2486-2485) · [Peiwei Wu’s ORCID](https://orcid.org/0009-0008-3096-1669).

## Results

1. **Unordered binary cubes.** Choiceless polynomial time with counting (CPT) decides CFI parity from adjacency in both Pago’s shared-pair graph and the Lichter–Schweitzer half-edge graph, for every dimension $n\ge1$. The face computation examines exactly $n9^{n-1}$ pairs of child rows before the seam test.
2. **Product coordinates.** If CPT interprets the binary edge fibres, the full gadget rows, and a bijection of the base with an unordered product whose factor orders sum to $O(\log N)$, then CPT decides parity. Here $N$ is the number of input atoms. A rectangle computation retains edges that change several coordinates. It applies to Hamming graphs, bounded-factor and bounded-sum Cartesian products, and folded cubes, including all 24 matching complements at $FQ_4$.
3. **Cyclic cubes.** In the fixed incidence, directed-successor and matching vocabulary, one program computes the total twist modulo $q$ for every $q\ge2$. Dimension, modulus and residue form a complete isomorphism invariant.
4. **Colored ring of cliques.** A private path of length $2^n$ at each vertex of the ring with $n\ge2$ cliques of size $n$ reduces the decision query to the logarithmic base-color-width theorem of Pakusa, Schalthöfer and Selman. The target has at most $6N$ CFI atoms.

## Finite verification

The full Python run with seed 20261209 passed all four suites. It checked 448 shared-pair and 410 half-edge cube cases in dimensions 1 through 5. At dimension three the half-edge fixtures include 256 distinct Hamilton-cycle mask twists and all 12 single edges. The two 222-element bundle expansions have identical stable 1-WL and 2-WL histograms after three and five passes, respectively, with 571 ordered-pair colors at 2-WL stability.

The rectangle suite checked both charges on six Cartesian products, on the cube with a body diagonal added, and on folded cubes with $2\le m\le6$. It tested all 3, 24, 5 and 6 matching-deletion charts for $m=3,4,5,6$, respectively. The cyclic suite checked every residue for eight dimension–modulus pairs, 35 cases in total. The two ring sizes each used zero-, one- and two-twist cases. Their padded bases have 81 and 272 vertices, and their target CFI graphs have 2,655 and 33,952 atoms. The uniform statements and polynomial resource bounds are proved in the manuscript. [Exact results](verification.json) · [Verifier](verify.py).

## Reproduction

The verifier uses the Python standard library and runs on Python 3.8 or later. The two clean builds used Tectonic 0.17.0 with the same TeX bundle. Run from the release directory. The commands write fresh outputs to a temporary directory so the recorded report and its checksum stay available for comparison.

~~~sh
paper=hypercube-box-product-cfi-cpt
work=$(mktemp -d)
python3 -B verify.py --output "$work/verification.json"

for run in first second; do
  mkdir "$work/$run"
  cp "$paper.tex" "$work/$run/"
  (cd "$work/$run" && SOURCE_DATE_EPOCH=1796774400 tectonic --keep-logs "$paper.tex")
done
cmp "$work/first/$paper.pdf" "$work/second/$paper.pdf"
cmp "$paper.pdf" "$work/first/$paper.pdf"
~~~

Both builds produced the same 17-page PDF byte for byte, with zero TeX warnings or box diagnostics. The fixed epoch sets the PDF creation timestamp to 9 December 2026 UTC, matching the manuscript and release date. The verification report includes elapsed times. The following comparison checks the seed, mode, status and every suite result across runs while allowing those timers to vary.

~~~sh
python3 - "$work/verification.json" <<'PY'
import json
import sys
from pathlib import Path

def results(path):
    report = json.loads(Path(path).read_text())
    checks = {name: suite["checks"] for name, suite in report["suites"].items()}
    return report["seed"], report["mode"], report["status"], checks

assert results("verification.json") == results(sys.argv[1])
PY
~~~

## Release checksums

| File | SHA-256 |
| --- | --- |
| hypercube-box-product-cfi-cpt.tex | bda72bbf4c8859123929eb52d92bc157a83cd07f44b4e44e83d4613a6766be30 |
| hypercube-box-product-cfi-cpt.pdf | b6eeab88bec7fe49bb6aa33f0fc4938e860bb949e3620a8763ada7cd54dcf484 |
| verify.py | 1507e7f97b51ed638b9f905a11df21ac27dac05c13a4fd151ed414b229944abc |
| verification.json | df73d55989d4a89606ab85b6121a0233d5d331e347c842fe31373dcf0bed790a |

The manuscript and documentation are licensed under CC BY 4.0. The verifier and its results use the MIT license. [License terms](LICENSE).
