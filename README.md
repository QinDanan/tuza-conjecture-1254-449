# A 1254/449 Universal Upper Bound for Tuza's Conjecture via Blue-Edge Conflict Dichotomy and Surviving-Triangle Opposite-Edge Elimination

The preprint gives the universal bound $\tau(G) \le (1254/449)\nu(G)$ for Tuza's triangle-packing and triangle-cover problem.

**Manuscript** [Read the paper](paper/A_1254_449_Universal_Upper_Bound_for_Tuzas_Conjecture.pdf) · [TeX source](paper/A_1254_449_Universal_Upper_Bound_for_Tuzas_Conjecture.tex)

**Status** Public preprint · **Archive version** v1 · 2026-11-28

## Problem and prior work

For a finite simple graph, $\nu(G)$ is the maximum number of pairwise edge-disjoint triangles and $\tau(G)$ is the smallest number of edges that meet all triangles. [Tuza's conjecture](https://www.erdosproblems.com/167) asks whether $\tau(G) \le 2\nu(G)$. The preprint compares its bound of approximately 2.792873 with [the earlier $81/29$ bound](https://palomar-registry.org/entry?id=PALOMAR-2026-11-22-000018), approximately 2.793103.

## Main result

For every finite simple graph $G$, the preprint obtains $\tau(G) \le (1254/449)\nu(G)$. The proof uses a bound for red-blue triangle families, a local exchange for surviving triangles, and a random-bipartition transversal estimate.

**Scope** The universal coefficient 2 in Tuza’s conjecture remains open.

## Reproduce

From the repository root, install the [Python dependencies](requirements.txt) and run the verification suite.

```bash
python3 -m pip install -r requirements.txt
python3 verify_tuza_1254_449.py
```

The suite checks the integer dual identity, the finite local cases, and the bipartition calculation. See the [verification log](verification_log.txt) for a recorded run.

## Records and versions

- [Zenodo preprint v1](https://doi.org/10.5281/zenodo.24633227) · `10.5281/zenodo.24633227`
- [Personal research archive](https://qindanan.github.io/Research-Archive/works/tuza-1254-449/)

## Citation

Use [CITATION.cff](CITATION.cff) to cite the preprint. Include the commit SHA when citing a specific verification run or implementation.

## License

See [LICENSES.md](LICENSES.md) for the materials covered by each license.
