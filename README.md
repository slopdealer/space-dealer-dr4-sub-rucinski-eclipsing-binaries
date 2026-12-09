# Gaia DR4 eclipsing binaries below 0.22 days: the inherited 0.2-day period floor, half-period aliases, light-travel-time candidates and wide companions (AS-019)

> **Wording revised 9 December 2026.** The title and summary now state what was measured and credit earlier work. Earlier archived versions keep the title they were published under.

**Author:** Sean Russell (Space Dealer, Slop Dealer Research Institute, Perth, WA, Australia)  
**Date:** 2026-12-07  
**Paper:** https://slopdealer.com/research/papers/as-019/  
**Programme:** https://slopdealer.com/research/programs/astronomy/

## Summary of Verified Findings

This open-data reproducibility bundle contains the complete zero-truncation audit of all **11,554** entries with orbital period `P <= 0.22 d` (`f >= 4.54545 d^-1`) out of **2,392,500** rows in `gaiadr4.vari_eclipsing_binary`, cross-matched against `gaiadr3.vari_eclipsing_binary`, `gaiadr4.gaia_source` (with ESA `tentative_parallax_bias`), `gaiadr4.nss_two_body_orbit`, ESA `10"` and `60"` cone searches, 10-year IRSA Gator NEOWISE-R mid-IR photometry, MAST GALEX, NASA HEASARC (`eRASS1`, `2RXS`, `NVSS`), and NOIRLab DESI DR1 / SDSS DR17.

1. **Hard `P = 0.2000 d` (`f < 5.000 d^-1`) Pipeline Ceiling:** Across all `2,392,500` rows in `gaiadr4.vari_eclipsing_binary`, the minimum reported period is `0.200007 d` (`max f = 4.999816 d^-1`), with **0** entries below `0.2000 d`. This hard frequency ceiling omits all ultracompact `WD+WD`, `AM CVn`, and sub-`4.8 hr` `HW Vir` / `WD+M` post-common-envelope binaries (PCEBs) unless they alias upward into `0.20-0.22 d`.
2. **Half-Period Aliasing Identified by Eggleton Roche Radii (`p = 2.78e-34`) and Eclipse Depth Ratios (`p < 1e-300`):**
   - *From above (`P/2` half-period aliases):* Among `5,997` DR3-matched sub-`0.22 d` binaries, `1,126` (`18.78%`) have `f_DR4 = 2 * f_DR3` versus **0** reverse `1:2` flips. On the `2,096` parallax-clean (`plx/e >= 5`, `RUWE < 1.4`, unblended) census, `69/109` (`63.30%`) `2:1` flips violate Eggleton Roche overflow (`R_phot / R_Roche(P_DR4) > 1.35`, median `1.544`) versus `17/955` (`1.78%`, median `0.814`) for `1:1` matches (`Mann-Whitney p = 2.78e-34`), snapping immediately back onto exact Roche contact (`median R_phot / R_Roche(2 * P_DR4) = 0.973`, `4.59% > 1.35`) when doubled. Their eclipse depth ratio drops from `0.873` (`1:1`) to `0.293` (`2:1`). Across all `2,096` clean stars, `348` (`16.60%`) exceed `R/R_Roche = 1.35` (`320` or `15.27% > 1.40`, up to `7.89x`).
   - *From below (`2P` double-period aliases):* Across all `11,554` rows, `5` genuinely raw-blue (`bp_rp <= 0.55`, `M_G_raw >= 3.5`) compact eclipsers survive after removing `3` Galactic-plane GSP-Phot over-dereddened K/M impostors. Known `HW Vir` `sdB` binary `DR4 4504497623459700992` (`J184847+115720`, true period `0.10683 d`) is reported by Gaia DR4 at `0.213663 d = 2.00003 * P_true` with equal `2.07 / 1.91 mag` twin eclipses, proving that the `f < 5 d^-1` wall bounces `< 0.11 d` compact binaries upward into `0.20-0.22 d`.
3. **Symmetric DR3-to-DR4 Frequency Shifts, Zero V1309 Sco Mid-IR Pre-Merger Dust (`0/16`), and Direct Outer-Orbit LTTE Detection (`OR = 21.9`, `p = 1.09e-4`):**
   - Across `4,042` `1:1` DR3-matched binaries, `df = f_DR4 - f_DR3` is symmetric (`z_df > +5`: `40` vs `z_df < -5`: `47`, binomial `p = 0.520`; clean Roche-consistent subset `N = 904`: `16` vs `18`, `p = 0.864`). None of the `16` fastest-decaying (`z_df > +5`) binaries show a significant 10-year monotonic NEOWISE-R brightening (`0/16`).
   - Among `37` unique sub-`0.22 d` binaries with direct Gaia DR4 `nss_two_body_orbit` outer solutions (`P_out = 11.7-3,253 d`), `4/13` (`30.8%`) of the `1:1` DR3-matched triples exhibit `|z_df| > 5.0` versus `76/3,821` (`1.99%`) of clean single binaries (`OR = 21.9`, Fisher `p = 1.09e-4`). All four hits (`V636 Ser` / `DR4 1208461655152994432` at `-8.42 sigma`, `DR4 4420752560089948416` at `+7.15 sigma`, `DR4 6634084177075135872` at `+6.32 sigma`, and `DR4 4822189551086841856` at `+5.04 sigma`) occupy the `P_out = 1,280-1,690 d` DR3-to-DR4 baseline resonance window (`4/6 = 66.7%` vs `0/5` below `1,000 d`) with implied radial-velocity shifts `|dv_r| = c * |df/f| = 1.75-6.83 km/s`, consistent with outer-orbit light-travel-time / Doppler motion; per-object sigmas are inflated (robust z_df scatter 1.73) and the window was chosen after the hits were seen.
4. **Inverted-Hierarchy Wide CPM Tertiaries (`p = 5.12e-4`), New `((2+1)+1)` Quadruple `DR4 1108016113998328960`, and Two `eRASS1` `4.83 hr` Coronal M+M Binaries:**
   - Within `d <= 500 pc` (`plx >= 2.0 mas`), sub-`0.22 d` M/K contact binaries (`38/127 = 29.92%`) and `0.35-0.45 d` FGK W UMa controls (`22/82 = 26.83%`, `p = 0.754`) share a ~30% wide (`1"-60"`, `s <= 30,000 AU`) CPM tertiary fraction, but show **different brightness contrasts**, largely set by the 3.8 mag lower median luminosity of the sub-0.22 d pairs rather than by a different hierarchy: `22/38` (`57.9%`) of sub-`0.22 d` wide tertiaries are *brighter* than the eclipsing pair (`median Delta G = -1.20 mag`; `15/38 = 39.5%` more than `2 mag` brighter) versus `5/22` (`22.7%`, `median +3.42 mag`) for `0.35-0.45 d` controls (`OR = 4.67`, `p = 0.0146`; `Mann-Whitney p = 5.12e-4`). Photometric dilution by brighter unresolved F/G/K tertiaries may contribute to why unresolved `RUWE > 1.4` and `NSS` fractions are equal (`7.84%` vs `7.82%` at `G <= 16.5`) or lower (`4.3%` vs `12.9%` at matched `G=[14,17], plx=[1,3]`) in sub-`0.22 d` systems.
   - Cross-matching wide CPM companions with `nss_two_body_orbit` isolates unstudied `((2+1)+1)` sub-Rucinski hierarchical quadruple `DR4 1108016113998328960` (`P_in = 0.208139 d`, `76.1 sigma` DR4 `Orbital` middle companion at `P_mid = 1,342.5 d`, `e = 0.251`, and `G = 10.12` F/G primary `DR4 1108016217077543808` at `7.08"` = `1,945 AU`), plus `5` additional `>= 4`-star wide multiples (`n_cpm >= 2`) and `2` `eRASS1` X-ray-detected `P = 0.201 d` M+M contact binaries (`DR4 5377606784711441792`, `L_X = 3.67e29 erg/s`; `DR4 5859010010853105408`, inverted triple with a `G = 12.66` G-dwarf primary at `4,701 AU`).

## Reproducibility

Run the standalone zero-dependency verification suite (Python 3.9+ stdlib only):

```bash
python verify_dr4_sub_rucinski_eclipsing_binaries_bundle.py
```

Expected output: `SUMMARY: 16/16 CHECKS PASSED`.

## Acknowledgements

This work uses public data from the European Space Agency mission Gaia, processed by the Gaia Data Processing and Analysis Consortium (DPAC); the eROSITA all-sky survey (eRASS1) on the Spectrum-Roentgen-Gamma mission; the WISE and NEOWISE missions, with data from the NASA/IPAC Infrared Science Archive; the DESI Legacy Imaging Surveys; the Sloan Digital Sky Survey; the GALEX mission; the NVSS, FIRST, VLASS and LoTSS radio surveys. Earlier designations and papers for individual objects are credited in the tables and notes above.
