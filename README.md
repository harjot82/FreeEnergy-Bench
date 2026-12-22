# FreeEnergy-Bench

**Reproducible alchemical free-energy estimation, convergence and uncertainty benchmark**

Independent research portfolio | Harjot Kaur

## Scientific question
How sensitive are alchemical free-energy estimates to estimator choice and retained sampling time, and which thermodynamic legs have weak adjacent-state overlap or limited effective samples?

Target alignment: Michigan State University posting 1169705 (Alex Dickson, Samik Bose and Andrea Gonzales), developing scalable, reproducible free-energy workflows bridging computational and experimental drug discovery. This project focuses on repeatable analysis and diagnostics of existing alchemical simulations, not new molecular dynamics production runs.

## Public data
Pinned alchemtest 1.0.0, PyPI package (121.5 MB wheel), GROMACS data with independent lambda windows. Both selected datasets are CC0 per dataset documentation: https://alchemtest.readthedocs.io/en/latest/gmx.html
- Benzene in water, I. Kenney, MDPOW/GROMACS, 5 Coulomb and 16 van der Waals windows, 40 ns/window, 300 K. Experimental hydration free energy −0.90 ± 0.20 kcal/mol (Mobley 2013; as reported in alchemtest).
- T4 lysozyme / n-phenylglycinonitrile, Z. Wu, GROMACS, complex (restraint/charge/VDW) and solution (charge/VDW) paths, documented 1 ns and 5 ns/window respectively, 300 K. Documentation reports computational reverse-path leg references −21.721 ± 0.089 and −7.679 ± 0.080 kcal/mol (protein and water, respectively). These are computational reference values, not independent experimental affinities.

The datasets are fetched by the package; exact file hashes, file counts, dataset descriptions and software versions are saved. No raw simulation output is redistributed; no private data or institutional code. MIT applies to original project code.

## Workflow
1. Inspect archive files and parse GROMACS XVG energies/derivatives using alchemlyb. Check one unique state per file, identical energy/derivative index, finite values, monotonic time and full evaluated-state grid.
2. Prespecified discard first 10% of each window. Estimate statistical inefficiency from neighboring reduced-energy gaps and nonconstant derivative series; use the maximum estimate to stride samples conservatively. Cap retained samples at 800 per window, spread evenly after striding. This proxy is not proof of decorrelation or equilibration. Report low-retained-sample flags (<20).
3. Run MBAR (multistate Bennett acceptance ratio), adjacent BAR (Bennett acceptance ratio) and TI (thermodynamic integration, trapezoidal rule) on matched retained configurations. Use documented 300 K and convert reduced free energies to kcal/mol with RT.
4. Assess forward and reverse 25%, 50%, 75% and full retained-frame subsets per window; full endpoints shared. Not independent replicates; no significance claims. MBAR overlap matrices and adjacent overlap flag below 0.03 are diagnostic heuristics, not formal acceptance thresholds.
5. Retain raw leg estimates with 0→1 decoupling sign. Reverse benzene hydration is minus the sum of its two decoupling legs. Report reverse lysozyme complex and ligand path estimates separately against documented computational references. Compute solution minus complex decoupling only as an **uncorrected cycle combination**. Without the missing analytical restraint-release and standard-state correction, this is NOT absolute binding free energy, and is not compared to an assay or Kd.
6. Statistical uncertainty: MBAR and TI endpoint uncertainty as supplied by estimators; BAR quadrature of adjacent uncertainties ignores shared-sample covariance. Combined leg errors assume independence. These do not capture model, force-field, integration-grid or systematic errors. A high overlap or visually flat curve is insufficient proof of convergence.

## Run
CPU Google Colab runtime. Install packages in cell 1, inspect data availability in preflight, then run benchmark. No credentials, GPU or manual data download. Package archive around 121.5 MB, actual analysis uses existing data and caps retained sample count. Runtime depends on download and estimator workload. Alternatively install requirements and run python -c "from freeenergy import run; print(run())". Synthetic math checks: python test_smoke.py (not molecular research results).

## Outputs
Window audit, input provenance and hashes, estimator matrices and uncertainties, MBAR overlap matrix per leg, adjacent overlap flags, forward/reverse convergence, combined cycle estimates, final comparisons and figures. The repository includes the actual Colab-generated CSV tables, figures, and provenance from a completed run. Run the notebook to regenerate them. The notebook itself is distributed without cell outputs.

## Executed benchmark results

Full retained-sampling estimates (kcal/mol; mean estimate ± estimator statistical SE):

| Quantity | BAR | MBAR | TI | Reference |
|---|---:|---:|---:|---:|
| Benzene hydration | −0.081 ± 0.051 | −0.091 ± 0.066 | −0.080 ± 0.071 | −0.900 ± 0.200 (experimental) |
| Lysozyme complex reverse | −21.391 ± 0.125 | −21.646 ± 0.142 | −21.385 ± 0.188 | −21.721 ± 0.089 (computational) |
| Lysozyme ligand reverse | −7.796 ± 0.086 | −7.763 ± 0.109 | −7.893 ± 0.117 | −7.679 ± 0.080 (computational) |
| Lysozyme uncorrected cycle | −13.596 ± 0.152 | −13.884 ± 0.179 | −13.492 ± 0.221 | Not an absolute binding free energy |

- All four parsed legs completed (5, 16, 30 and 20 unique lambda windows respectively). Of 134,071 raw frames, 34,640 were retained after discard, stride and cap. No window fell below 20 retained samples.
- Benzene estimates agree with each other, but differ from experiment by 0.81–0.82 kcal/mol. Agreement and small estimator uncertainty do not establish accuracy.
- MBAR is closest to the documented computational references for these two lysozyme legs (absolute errors 0.075 and 0.084 kcal/mol); this is not evidence of general estimator superiority.
- Two neighboring pairs in the complex leg have overlap below 0.03 in at least one direction. The complex leg also shows approximately 0.8 kcal/mol forward/reverse differences at the 25% sampling fraction. Convergence is not established by these diagnostics.

### Figures

![Benzene hydration convergence](figures/benzene_hydration_convergence.png)

![Lysozyme complex convergence](figures/lysozyme_complex_reverse_convergence.png)

![Lysozyme complex MBAR overlap](figures/lysozyme_complex_overlap.png)

Additional plots are in [figures](figures/) and machine-readable outputs in [results](results/).

### Output verification

Run `python verify_outputs.py` to check the included 42 output hashes and exported table consistency, including window arithmetic, estimator endpoints, overlap flags, cycle signs, statistical error propagation and summary values. See [verification report](verification_report.json). This audit does not independently refit estimators, rerun MD or verify original source XVG bytes; source hashes are recorded in provenance. Re-executing the notebook is the separate computational reproduction step.

## Limitations
Two public benchmark systems, no de novo MD or FEP execution; no replicate trajectories, selection of burn-in and cap are pragmatic, correlated slow modes may be missed. Truncated subsets share data. TI integration discretization and BAR correlation assumptions matter. Experimental comparison only for benzene hydration; force-field discrepancy cannot be diagnosed purely from sampling statistics. No absolute binding free energy or prospective ligand ranking claim. No evidence of general accuracy across proteins.

## References
- MSU posting 1169705: https://careers.msu.edu/jobs/postdoctoral-scholar-fixed-term-east-lansing-michigan-united-states-f881b412-b53d-4252-8ac1-cee4fd846d9c
- alchemtest GROMACS dataset documentation: https://alchemtest.readthedocs.io/en/latest/gmx.html
- alchemlyb estimators: https://alchemlyb.readthedocs.io/en/stable/
- Bennett, J. Comput. Phys. (1976), DOI 10.1016/0021-9991(76)90078-4.
- Shirts & Chodera, J. Chem. Phys. (2008), DOI 10.1063/1.2978177.
- Boyce et al., J. Mol. Biol. (2009), 394, 747–763 (as cited in the dataset documentation).
- Dickson & Roussey, J. Chem. Phys. (2020), DOI 10.1063/5.0020600; context for MSU interest in free-energy methods, not used to generate these results.

The project code is released under the MIT License. AI tools assisted in code development. The notebook was executed by the author using publicly available benchmark datasets.
