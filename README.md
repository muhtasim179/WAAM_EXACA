# ExaCA Grain Growth Simulations for IN625 and H13

Grain growth during solidification is simulated with [ExaCA](https://github.com/LLNL/ExaCA), a cellular automata code. The model is first validated for the nickel alloy IN625 and then applied to a weld bead.

- **Validation:** developers' reference case, time step, growth law, Hunt–Gäumann theory, and two laser tracks measured by NIST (AM-Bench 2018-02)
- **H13 bead:** solidification without and with a 50 mT magnetic field, using temperatures from a CFD model. These runs are preliminary.

## Repository structure

```text
WAAM_EXACA/
├── validation/
│   ├── 1.1_reference_case/    comparison with the developers' example
│   ├── 1.2_time_step/         effect of halving the time step (Al-5Mg case)
│   ├── 1.3_growth_law/        tip undercooling against the IN625 growth law
│   ├── 2_hunt_gaumann/        columnar to equiaxed transition against theory
│   ├── 3_nist_case_B/         grain statistics against the NIST EBSD map
│   └── 4_nist_case_A/         misorientation angles against experiment
├── h13_preliminary/           H13 bead, B = 0 and 50 mT
└── common/                    scripts shared by all cases
```

In every case folder, `run.sh` runs the case, `compare.py` prints the comparison, and `results/` holds my results. The `.vti` files open in ParaView.

## Usage

ExaCA has to be installed first. The validation was run with version 2.2.0-dev (commit `fc5cdaf`), without changes.

```bash
pip install -r requirements.txt
export EXACA_PREFIX=$HOME/exaca-install
python3 validation/3_nist_case_B/compare.py
```

## References

- ExaCA: Rolchigo et al. (2022), *Comput. Mater. Sci.* 214, 111692. https://doi.org/10.1016/j.commatsci.2022.111692
- IN625 settings: Knapp et al. (2023), *Comput. Mater. Sci.* 218, 111904. https://doi.org/10.1016/j.commatsci.2022.111904
- IN625 properties: Gan et al. (2019), *Integr. Mater. Manuf. Innov.* 8, 178–193. https://doi.org/10.1007/s40192-019-00130-x
- Laser temperature formula: Eagar and Tsai (1983), *Welding Journal* 62(12), 346s–355s
- Columnar to equiaxed theory: Hunt (1984), *Mater. Sci. Eng.* 65, 75–83. https://doi.org/10.1016/0025-5416(84)90201-5; Gäumann et al. (2001), *Acta Mater.* 49, 1051–1062. https://doi.org/10.1016/S1359-6454(00)00367-0
- NIST melt pool size: Lane et al. (2020), *Integr. Mater. Manuf. Innov.* 9, 16–30
- NIST grain map: Stoudt et al. (2020), *Integr. Mater. Manuf. Innov.* 9, 54–69
- Misorientation experiment: Yuan et al. (2024), *Addit. Manuf.* 92, 104401
- Al6061 growth law (time-step check): Kanak et al. (2025), https://arxiv.org/abs/2511.15725
