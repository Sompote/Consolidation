# Field cases for layered one-dimensional consolidation without vertical drains

Compiled 13 October 2026 for the layered exact-solution paper in `~/ENV2/Terzaghi`. Three cases are documented well enough to run a layered model, and a fourth (Murro) is documented only partly. The two Swedish test fills, Lilla Mellösa (Väsby) and Skå-Edeby Area IV, are the strongest cases because the original SGI reports are open access, the clay is drained at both the top and a sand or till base, the layers have clearly different compressibility and permeability, and settlement has been read for 45 to 55 years. Haarajoki section 35840 is a good third case with a modern parameter table, but it is a narrow road embankment over 20 m or more of clay, so the load is far from one-dimensional below about 7 m.

## Read this first: three caveats that decide how the comparison can be written

The first caveat is creep. Larsson (1986) ran a layered consolidation program (CONMULT) with the laboratory parameters reproduced below for both Swedish fills and found that settlements calculated without creep were only about half of the measured values for most of the consolidation process, whereas the run with creep matched the field record (Report 29, Sect. 5.3.2 and 6.3.2, Figs. 31 and 45 to 46, PDF pp. 72 to 74 and 93 to 97). Chang (1981) reached the same conclusion at Lilla Mellösa with a Schiffman multilayer Terzaghi analysis that used his own Table 1 values, since the observed curve ran ahead of the theory (Report 13, Fig. 51, PDF pp. 106 to 107). An exact linear layered solution driven by laboratory c_v and m_v will therefore under-predict these records, so the paper should either present the comparison as a test of what primary consolidation alone can explain or back-fit c_v and say so plainly. A back-fitted case is a calibration, not a validation.

The second caveat is load reduction by submergence. Both Swedish fills sank more than 1 m into the groundwater, so the effective load fell with time. Chang (1981, Fig. 16) gives 40.6 kPa on 21 Nov 1947, 27.5 kPa on 27 July 1965 and 23.7 kPa on 2 Dec 1979 at Lilla Mellösa, and Larsson (1986) modelled the reduction as 8 kPa per metre of settlement at Lilla Mellösa and 10 kPa per metre at Skå-Edeby, which removed about one third of the Skå-Edeby load within 25 years. A constant-load model is defensible only for the early part of the records, roughly the first 5 to 10 years, unless the model accepts a load that decreases with settlement.

The third caveat is geometry. The Swedish fills are 30 m square and 35 m in diameter over 12 to 14 m of clay, so the centre-line Boussinesq factor stays above about 0.8 to the base (computed below), and Larsson notes some three-dimensional drainage at Skå-Edeby. Haarajoki (20 m base width over 22 m or more of clay) and Murro (18 m by 38 m base over 23 m of clay) are much worse, so a one-dimensional model there needs a depth-varying initial excess pore pressure and still ignores lateral flow and lateral deformation.

## Provenance tags used in every table

Page numbers refer to the page index of the local PDF ("PDF p.") unless stated as printed pages, because the scanned SGI reports carry different printed numbers. The tags are [T] for a value printed in a source table, [X] for a value stated in source text, [Dv] for a value extracted from a vector chart in a PDF by reading the marker coordinates in the drawing commands (accuracy limited only by the marker size), [Dr] for a value digitised by pixel analysis of a raster chart, [Dvis] for a value read by eye from a scanned figure, [C] for a quantity I computed from sourced inputs (script `scripts/derived_params.py`, output `digitised/derived_params_output.txt`), and [A] for an assumption that no source states. No number below without one of the first five tags should be presented as measured.

## Summary of completeness

| Case | Layers with own parameters | Compressibility | Permeability or c_v | Drainage stated | Load history | Settlement record | Pore pressure | Source back-fit available |
|---|---|---|---|---|---|---|---|---|
| A. Lilla Mellösa (Väsby) undrained fill, Sweden, 1947 | 7 [T] (Chang) and 8 [Dvis] (Larsson) | m_v, C_c, e0 per layer [T] | c_v per layer [T]; k profile [Dvis] | top and base drained [X] | 2.5 m, 40.6 kPa, 25 days [X]; decreasing load [X] | 0 to 57 yr, 4 surface markers [Dv] | profiles 1968, 1979, 2002 [Dv] | Chang single-layer c_v = 4e-4 cm2/s [X]; Larsson CONMULT [X] |
| B. Skå-Edeby Area IV, Sweden, 1957 | 8 [Dvis] | M0, ML, M', σ'c, σ'L per layer [Dvis] | k per layer and β_k [Dvis] | top and base drained [X] | 1.5 m, 27 kPa, about 1 month [X] | 0 to 45 yr, surface plus 4 depths [Dv] | profiles 1971, 1982, 2002 [Dv] | Mesri and Huvaj-Sarihan c_v = 0.93 to 1.04 m2/yr [T]; Larsson CONMULT [X] |
| C. Haarajoki section 35840, Finland, 1997 | 11 [T] | e0, POP, λ, κ (MCC) per layer [T] | k only for crust and soft clay as two values [T, Cudny] | top and base drained [X] | 3.0 m in 6 lifts over 35 days [Dv]; γ = 21 kN/m3 [X] | 0 to 5.2 yr, centre line [Dr] | total pore pressure at 2, 4, 7, 10, 15 m [Dr] | MCC, S-CLAY1, S-CLAY1S FE predictions (Yildiz 2009) |
| D. Murro, Finland, 1993 (partial) | 13 [T] | only w and correlations [T, X] | k0 per layer [T] | top and base drained [X] | 2.0 m, 18 days [X] | 0 to 10.5 yr [Dv] | none obtained | SETTLE program, Aalto et al. 2005 |

## Case A. Lilla Mellösa (Upplands Väsby), undrained test fill of 1947

### Sources

1. Chang, Y.C.E. (1981). *Long term consolidation beneath the test fills at Väsby, Sweden*. Swedish Geotechnical Institute (SGI) Report No. 13, Linköping, 191 pp. URN urn:nbn:se:swedgeo:diva-192. PDF: https://www.diva-portal.org/smash/get/diva2:1299957/FULLTEXT01.pdf (local: `SGI_Report13_Chang_1981_Vasby.pdf`, scanned with OCR).
2. Larsson, R. (1986). *Consolidation of soft soils*. SGI Report No. 29, Linköping. PDF: https://www.diva-portal.org/smash/get/diva2:1299960/FULLTEXT01.pdf (local: `SGI_Report29_Larsson_1986_Consolidation_soft_soils.pdf`), Chapter 5, Fig. 29 to 34.
3. Larsson, R. and Mattsson, H. (2003). *Settlements and shear strength increase below embankments: long-term observations and measurement of shear strength increase by seismic cross-hole tomography*. SGI Report No. 63, Linköping. URN urn:nbn:se:swedgeo:diva-215. PDF: https://www.diva-portal.org/smash/get/diva2:1299981/FULLTEXT01.pdf (local: `SGI_Report63_Larsson_Mattsson_2003.pdf`), Sect. 3.1, Figs. 4 to 13.
4. Supporting: Degago, S.A. and Grimstad, G. (2016). Evaluation of soil parameters for creep calculations of field cases. Proc. NGM 2016, Reykjavik, pp. 651 to 660 (ISSMGE library, local `Degago_Grimstad_2016_NGM_Vasby.pdf`), which uses a single-layer parameter set and a constant k = 4.0e-5 m/day.

Väsby and Lilla Mellösa are the same site. SGI built three fills there: a drained fill (paper drains to 5 m) begun 22 Oct 1945, a 0.3 m fill, and the undrained fill without drains begun 27 Oct 1947 (Chang 1981, Sect. 4.1 and 4.3). Only the undrained fill is used here.

### Geometry, loading and drainage

The undrained fill is 2.5 m of gravel with density 1.7 t/m3, a 30 m by 30 m base and 1:1.5 slopes, built in 25 days after 0.3 m of organic topsoil was scraped off, and the net vertical stress increase was 40.6 kPa [X, R29 PDF p. 71; R63 PDF p. 23]. Chang's Fig. 16 dates the full load of 40.6 kPa to 21 Nov 1947 and shows it falling to 27.5 kPa by 27 July 1965 and 23.7 kPa by 2 Dec 1979 because the fill sank below the water table [Dvis, labels printed on the figure]. The groundwater level is about 0.8 m below ground with a hydrostatic distribution and little seasonal change [X, R29 PDF p. 70]. The clay rests on a thin layer of sand on bedrock at about 14 m [X, R63 PDF p. 21; Chang Figs. 5 to 6], and Larsson (1986, PDF p. 72) treated the lower boundary and the upper 0.5 m of desiccated crust as free draining. The measured excess pore pressure profiles below confirm drainage at both boundaries, since they fall to zero at about 0.8 m and at 13.5 to 14.3 m.

| Quantity | Value | Tag and source |
|---|---|---|
| Fill height, density | 2.5 m, 1.7 t/m3 | [X] R29 PDF p. 71, R63 PDF p. 23 |
| Base, slopes | 30 m x 30 m, 1:1.5 (top about 22.5 m x 22.5 m) | [X]; top width [C] |
| Construction | started 27 Oct 1947, 25 days, full load 21 Nov 1947 | [X] Chang Sect. 4.1 and 4.3 (PDF pp. 36, 43); [Dvis] Chang Fig. 16 (PDF p. 46) |
| Net load | 40.6 kPa (1947), 27.5 kPa (1965), 23.7 kPa (1979) | [X]/[Dvis] Chang Table 1, Table 2, Fig. 16 |
| Load reduction model used by Larsson | 8 kPa per m of settlement | [X] R29 PDF pp. 72 to 73 |
| Settlement during construction | 0.065 m | [X] R29 PDF p. 71, Chang PDF p. 91 |
| Water table | 0.8 m below ground, hydrostatic | [X] R29 PDF p. 70 |
| Top boundary | drained (gravel fill), and Larsson also drains the upper 0.5 m crust | [X] R29 PDF p. 72 |
| Base boundary | drained, thin sand layer on bedrock at about 14 m | [X] R63 PDF p. 21, Chang summary (PDF p. 13) |

### Layer parameters as tabulated by Chang (1981), Table 1, initial (1947) state

This is the cleanest layered data set found in the whole search, because every value is printed in a table [T, Chang 1981, printed p. 91, PDF p. 93]. Chang's note 2 says c_v was deduced from oedometer results with a thickness-weighted average of 7.0e-4 cm2/s, and his Table 2 repeats the layering for 1968 with the same C_c and m_v and a weighted c_v of 1.2e-4 cm2/s. The unit conversions in the last three columns are mine [C] (1 t = 9.81 kN, 1 cm2/s = 3156 m2/yr, k = c_v m_v γ_w).

| Layer | Thickness H (m) [T] | Depth (m) [C] | Soil (Chang Sect. 3) | E (kPa) [T] | C_c [T] | m_v (m2/t) [T] | c_v (cm2/s) [T] | e0 [T] | ρ (t/m3) [T] | Skempton A [T] | m_v (m2/MN) [C] | c_v (m2/yr) [C] | implied k (m/s) [C] |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| I | 2.2 | 0 to 2.2 | brown-grey organic clay, upper 0.5 m dry crust | 7000 | 2.19 | 0.050 | 1.7e-3 | 2.85 | 1.40 | 1.1 | 5.10 | 5.37 | 8.5e-9 |
| IIa | 1.6 | 2.2 to 3.8 | green-black sulphide clay | 5600 | 2.53 | 0.050 | 6.5e-4 | 3.06 | 1.34 | 1.1 | 5.10 | 2.05 | 3.3e-9 |
| IIb | 1.9 | 3.8 to 5.7 | green-black sulphide clay | 6000 | 2.27 | 0.037 | 2e-4 | 2.95 | 1.39 | 1.1 | 3.77 | 0.63 | 7.4e-10 |
| IIc | 1.6 | 5.7 to 7.3 | green-black sulphide clay | 6300 | 2.24 | 0.035 | 2e-4 | 2.45 | 1.43 | 1.1 | 3.57 | 0.63 | 7.0e-10 |
| III | 3.8 | 7.3 to 11.1 | grey uniform postglacial clay | 7600 | 1.27 | 0.032 | 5e-4 | 2.20 | 1.54 | 0.8 | 3.26 | 1.58 | 1.6e-9 |
| IVa | 0.7 | 11.1 to 11.8 | glacial varved clay, overconsolidated | 10000 | OC | 0.026 | 9e-4 | 2.00 | 1.56 | 0.3 | 2.65 | 2.84 | 2.3e-9 |
| IVb | 1.7 | 11.8 to 13.5 | glacial varved clay, overconsolidated | 9500 | OC | 0.028 | 9e-4 | 1.50 | 1.72 | 0.3 | 2.85 | 2.84 | 2.5e-9 |

The layer thicknesses sum to 13.5 m, slightly less than the 14 m depth to the sand given in the text, and Chang's layered analysis set the initial excess pore pressure in the overconsolidated glacial clay (IVa, IVb) to zero (Chang PDF p. 106). E is the undrained modulus from E = 400 τ_fu and is not a consolidation parameter. A direct check with these m_v values and a uniform 40.6 kPa gives a final primary settlement of about 2.1 m [C], whereas Chang's single-layer analysis assumed S∞ = 1.80 m for 40.6 kPa and 1.35 m for 27.5 kPa [X, Chang PDF p. 104]. The implied permeability of layers I and IIa (3 to 8.5e-9 m/s) is about ten times the CRS values that Larsson reports for the same depths (below), so the top-layer c_v in Table 1 should be treated with caution.

### Layer parameters used by Larsson (1986) for the same fill, Fig. 30

Larsson's model is the Swedish modulus model, with a constant modulus M0 below the preconsolidation pressure σ'c, a constant modulus ML above it, a permeability k_i at zero strain that falls with vertical strain ε as log k = log k_i − β_k ε, since β_k = −Δlog k/Δε (R29 PDF p. 26), and a creep parameter α_s. The values below were read by pixel tracing of the scanned step plots [Dvis], with an estimated accuracy of ±1 kPa for σ'c, ±150 kPa for M0, ±5 kPa for ML, ±10 % for k and ±0.05 for β_k and α_s. Larsson's figure gives no σ'L or M' panel for this site, so the ML branch is the only post-yield modulus available here.

| Depth (m) | σ'c (kPa) | M0 (kPa) | ML (kPa) | k_i (m/s) | β_k | α_s,max (%) |
|---|---|---|---|---|---|---|
| 0.0 to 0.5 | at or above 100 (plot frame) | 10,200 | 356 | 5.3e-10 | 3.0 | 0 |
| 0.5 to 1.5 | 31 | 6,080 | 208 | 6.6e-10 | 3.0 | 3.5 |
| 1.5 to 3.0 | 20 | 5,220 | 186 | 8.2e-10 | 3.2 | 3.7 |
| 3.0 to 5.0 | 26 | 5,220 | 205 | 6.4e-10 | 3.2 | 3.5 |
| 5.0 to 7.0 | 33 | 5,960 | 205 | 4.9e-10 | 3.5 | 3.0 |
| 7.0 to 9.0 | 50 | 7,230 | 205 | 7.8e-10 | 3.5 | 2.5 |
| 9.0 to 10.0 | 64.5 | 8,430 | 233 | 9.5e-10 | 3.8 | 2.0 |
| 10.0 to 11.0 | 64.5 | 8,430 | 260 | about 1e-9 (on frame) | 3.8 | 2.0 |
| 11.0 to 13.0 | 83 | 9,550 | 320 | about 1e-9 (on frame) | 3.0 | 2.0 |
| 13.0 to 14.0 | at or above 100 (plot frame) | 10,600 | about 380 | about 1e-9 (on frame) | 3.0 | 1.0 |

Larsson's text adds that the clay between 2 and 6 m is overconsolidated by only 2 to 3 kPa while the lower clay is overconsolidated by about 12 kPa [X, R29 PDF p. 70], and Report 63 (PDF p. 29) gives an average CRS permeability that fell from about 9e-10 to 2.5e-10 m/s below the fill by 2002 [X]. The computed final settlement without creep was just under 1.40 m, reached in 1966, and the settlement was 1.65 m in 1979 and just over 2.0 m in 2002 [X, R63 PDF p. 23].

### Measured surface settlement below the centre

Report 63 Fig. 5 is a vector chart, so the marker positions were read from the PDF drawing commands and calibrated to the axis tick marks drawn on the same page [Dv, `scripts/export_csv.py`]. Four surface markers are plotted and their spread is given, while the full series (4 x 48 points plus the 2.5, 5 and 7.5 m markers that are not exported) are in `digitised/lillamellosa_undrainedfill_fig5_settlement.csv`. The extraction is exact to the plotted position, about ±1 mm and ±0.5 % in time, so the uncertainty is in the field data, not the digitising. Report 63 does not state the time origin. I read Chang's dated Fig. 16 (origin 21 Nov 1947) by eye at about ±0.03 m, and the two records agree at about 1,000 days while the Report 63 mean runs 0.05 to 0.13 m above Chang between about 1,300 and 6,000 days, which an earlier Report 63 origin would make worse, not better. I therefore take t = 0 as the end of loading in November 1947 [A] and attribute the gap to marker choice or levelling datum, which I could not resolve. The last point (20,890 days) would then fall in 2005, two years after the report, so the absolute time of the late points is uncertain by up to about 900 days, which is 0.02 log cycles.

| t (days) | t (years) | Mean of 4 surface markers (mm) | Range (mm) |
|---|---|---|---|
| 15 | 0.04 | 52 | 41 to 66 |
| 51 | 0.14 | 73 | 65 to 92 |
| 93 | 0.25 | 132 | 111 to 157 |
| 203 | 0.56 | 185 | 156 to 218 |
| 350 | 0.96 | 226 | 187 to 269 |
| 506 | 1.39 | 264 | 217 to 315 |
| 722 | 1.98 | 312 | 258 to 366 |
| 1010 | 2.77 | 387 | 329 to 442 |
| 1193 | 3.27 | 444 | 386 to 503 |
| 1275 | 3.49 | 534 | 476 to 584 |
| 1473 | 4.03 | 620 | 568 to 666 |
| 1742 | 4.77 | 715 | 665 to 757 |
| 2036 | 5.57 | 770 | 720 to 813 |
| 2628 | 7.20 | 898 | 853 to 935 |
| 2908 | 7.96 | 983 | 944 to 1016 |
| 3553 | 9.73 | 1124 | 1092 to 1154 |
| 4019 | 11.00 | 1174 | 1143 to 1199 |
| 5074 | 13.89 | 1229 | 1204 to 1250 |
| 5930 | 16.24 | 1340 | 1320 to 1356 |
| 7246 | 19.84 | 1404 | 1386 to 1417 |
| 8368 | 22.91 | 1454 | 1437 to 1468 |
| 9467 | 25.92 | 1529 | 1518 to 1545 |
| 10709 | 29.32 | 1616 | 1605 to 1631 |
| 11313 | 30.97 | 1652 | 1640 to 1667 |
| 12495 | 34.21 | 1721 | 1712 to 1738 |
| 13824 | 37.85 | 1768 | 1747 to 1789 |
| 14628 | 40.05 | 1804 | 1783 to 1824 |
| 16156 | 44.23 | 1876 | 1834 to 1956 |
| 17481 | 47.86 | 1908 | 1890 to 1931 |
| 19110 | 52.32 | 1968 | 1946 to 2001 |
| 20890 | 57.19 | 1998 | 1986 to 2022 |

The step between 1193 and 1275 days appears in all four surface markers, so it is a feature of the record (possibly a re-levelling or a marker change), not a digitising error. Chang (1981) Fig. 16 also gives dated readings for the markers at 2.04, 3.25, 4.25, 5.01 and 7.29 m, which would allow a layer-by-layer comparison, but that figure is a scan and I did not digitise it beyond the cross-check.

### Measured excess pore pressure profiles

Report 63 Fig. 6 is also a vector chart, and the markers are in `digitised/lillamellosa_fig6_excess_pore_pressure.csv` [Dv]. The 1968 profile peaks at 29.7 kPa at 5.0 m, the 1979 profile at 23.0 kPa at 8.0 m, and three 2002 verticals at 11 to 13 kPa near 9 m, so in 2002 about a third of the original 40.6 kPa was still carried by pore water in the middle of the layer. Report 63 (PDF p. 20) gives the accuracy of the 2002 readings as ±2 kPa and notes that the original piezometers of 1947 were unreliable.

### Back-fitted or comparison values from the sources

Chang fitted a single 7.0 m half-thickness (14 m doubly drained) with c_v = 4.0e-4 cm2/s (1.26 m2/yr) partly to the field curve, giving t = 39 T_v years, and showed that neither this nor the layered Table 1 values reproduce the observed shape (Chang PDF pp. 103 to 107, Table 3, Figs. 50 to 51) [X, T]. His Table 3 gives the degree of consolidation against time for that fit (10 % at 0.31 yr, 50 % at 7.60 yr, 90 % at 31.85 yr, with S = 0.18 to 1.62 m for 40.6 kPa) [T]. Larsson's CONMULT results with and without creep are plotted in Report 29 Fig. 31 (not digitised).

## Case B. Skå-Edeby, undrained circular test fill (Test Area IV), 1957

### Sources

1. Hansbo, S. (1960). *Consolidation of clay, with special reference to influence of vertical sand drains: a study made in connection with full-scale investigations at Skå-Edeby*. SGI Proceedings No. 18, Stockholm (DiVA lists 1961). PDF: https://www.diva-portal.org/smash/get/diva2:1300147/FULLTEXT01.pdf (local: `SGI_Proc18_Hansbo_1960_SkaEdeby.pdf`), Chapter 5, Figs. 34, 39, 50, 56, 66, 78 and Table 7.
2. Larsson (1986), SGI Report 29 (above), Chapter 6, Figs. 41 to 46.
3. Larsson and Mattsson (2003), SGI Report 63 (above), Sect. 3.2, Figs. 14 to 26.
4. Mesri, G. and Huvaj-Sarihan, N. (2009). The Asaoka method revisited. Proc. 17th ICSMGE, Alexandria, pp. 131 to 134, doi:10.3233/978-1-60750-031-5-131 (local: `Mesri_HuvajSarihan_2009_ICSMGE_Asaoka_SkaEdeby.pdf`).

### Geometry, loading and drainage

Area IV is a circular gravel fill 35 m in diameter at the base with 1:1.5 slopes, 1.5 m high with a measured average density of 1.79 t/m3, which gives 27 kPa, and no sand drains were installed [X, Hansbo PDF p. 74; R29 PDF p. 90]. It was built in June and July 1957, and Report 29 Fig. 45 starts its time axis at 31 May 1957, which matches the first marker of Report 63 Fig. 19b at 1957.40 [Dv]. Hansbo's Fig. 78 shows the overload rising in steps during June and July 1957 but the steps cannot be separated reliably for Area IV, so a ramp over about 30 days ending in early July 1957 is the best available description [Dvis, A]. The depth to firm bottom varies from 9 to 15 m across the field with an average near 11 m (Hansbo PDF p. 71), Report 63 gives 12 to 15 m for the fill locations, and Larsson used 12 m for Area IV [X]. Bedrock or dense till lies below the clay and both are free draining, while the groundwater level varies between the surface and 1 m depth by up to ±0.5 m seasonally [X, R29 PDF pp. 87 and 89]. Larsson treated the lower boundary and the upper 1 m of crust and root-channelled clay as free draining and assumed the water table at 1 m with a load reduction of 10 kPa per metre of settlement [X, R29 PDF p. 93].

### Layer parameters used by Larsson (1986), Fig. 44

The values come from pixel tracing of the scanned step plots, with layer boundaries read to ±0.05 m [Dvis]. σ'L is the stress at the end of the constant-ML range, after which M = ML + M'(σ' − σ'L). The ML value of the crust (0 to 1 m) is off the 500 kPa scale and does not matter here because σ'c = 100 kPa is never exceeded in that layer.

| Depth (m) | Soil (Fig. 42 of R29) | σ'c (kPa) | σ'L (kPa) | M0 (kPa) | ML (kPa) | M' (-) | k_i (m/s) | β_k | α_s,max (%) |
|---|---|---|---|---|---|---|---|---|---|
| 0.0 to 1.0 | dry crust | 100 | not plotted | 10,050 | above 500 | 9.9 | 9.1e-10 | about 3.5 | 0 |
| 1.0 to 1.5 | grey-green organic clay | 35 | 78 | 6,100 | 352 | 10.5 | 9.1e-10 | about 3.5 | 2.0 |
| 1.5 to 3.0 | grey-green organic clay | 23 | 42 | 3,990 | 250 | 11.7 | 6.2e-10 | about 3.5 | 2.0 |
| 3.0 to 5.0 | grey varved clay | 28 | 45 | 5,040 | 243 | 12.6 | 4.8e-10 | about 3.5 | 2.0 |
| 5.0 to 7.0 | grey varved clay | 39 | 60 | 6,610 | 250 | 12.8 | 4.15e-10 | about 3.5 | 1.6 |
| 7.0 to 9.0 | grey-brown varved clay | 50.5 | 79 | 8,650 | 311 | 12.8 | 4.15e-10 | about 3.5 | 1.3 |
| 9.0 to 11.0 | grey-brown varved clay, silt seams | 63.5 | 99 | 10,950 | 400 | 12.8 | 3.7e-10 | about 3.5 | 1.3 |
| 11.0 to 12.0 | varved clay above till or rock | 74 | 114 | 11,840 | 491 | 12.8 | 3.3e-10 | about 3.5 | 0.8 |

Estimated reading accuracy is ±1 kPa for σ'c and σ'L, ±150 kPa for M0, ±5 kPa for ML, ±0.3 for M', ±5 % for k and ±0.1 for β_k and α_s. Bulk density for computing σ'v0 was read by eye from Hansbo Fig. 50 for Area IV at 1 m intervals [Dvis, ±0.02 t/m3]: 1.43 (1 m), 1.46 (2 m), 1.51 (3 m), 1.52 (4 and 5 m), 1.58 (6 m), 1.63 (7 m), 1.62 (8 m), 1.60 (9 m) and 1.70 t/m3 (10 to 12 m). The same figure gives a water content of about 90 % at 1 to 2 m, about 80 % at 3 to 5 m, 62 to 68 % at 6 to 8 m and 52 to 59 % at 9 to 11 m [Dvis, ±3 %]. Hansbo's Fig. 56 shows incremental oedometer curves and c_v for Area IV samples from 2, 5 and 8 m, with c_v between about 0.4e-4 and 2e-4 cm2/s (0.13 to 0.6 m2/yr) over 0.3 to 3 kg/cm2 [Dvis], and Report 29 (PDF p. 89) states the clay is practically normally consolidated below the crust with an OCR of at least 1.15.

### Secant m_v and c_v for the actual load step, derived by me

These values are not in any source [C]. They integrate Larsson's modulus model from σ'v0 (water table at 1 m, densities above) to σ'v0 + Δσ and use c_v = k_i/(m_v γ_w), so they ignore the permeability decrease with strain and the creep that Larsson included. The Boussinesq factor is for a uniform circular load of radius 17.5 m.

| Depth (m) | σ'v0 (kPa) | I (circle) | ε for Δσ = 27 kPa (%) | m_v (m2/MN) | c_v (m2/yr) |
|---|---|---|---|---|---|
| 0.0 to 1.0 | 7.0 | 1.000 | 0.27 | 0.10 | 29 |
| 1.0 to 1.5 | 15.1 | 1.000 | 2.34 | 0.87 | 3.4 |
| 1.5 to 3.0 | 19.4 | 0.998 | 9.28 | 3.44 | 0.58 |
| 3.0 to 5.0 | 27.8 | 0.989 | 10.25 | 3.80 | 0.41 |
| 5.0 to 7.0 | 38.0 | 0.966 | 10.18 | 3.77 | 0.35 |
| 7.0 to 9.0 | 49.8 | 0.928 | 8.47 | 3.14 | 0.43 |
| 9.0 to 11.0 | 61.8 | 0.878 | 6.34 | 2.35 | 0.51 |
| 11.0 to 12.0 | 72.1 | 0.834 | 5.12 | 1.90 | 0.56 |

The resulting one-dimensional primary settlement for 27 kPa is about 0.91 m, which is above Larsson's 0.75 m because he reduced the load for submergence, and below the Asaoka end-of-primary estimate of 1.07 m. The laboratory-based c_v of 0.35 to 0.6 m2/yr in the soft layers is a third to a half of the field value that Mesri and Huvaj-Sarihan back-calculated (below), which is the usual field-to-laboratory ratio for these clays and shows how much the comparison depends on which c_v is used.

### Measured surface settlement below the centre

Report 63 Fig. 19a is a vector chart, so the values are exact plotted positions calibrated to the drawn tick marks [Dv, residual −0.4 mm at the 1-day anchor]. The origin is 31 May 1957 (see above). Markers at 1.5, 2.5, 5.0 and 7.5 m depth are in `digitised/skaedeby_areaIV_fig19a_settlement.csv`, two 1.5 m series are plotted in the source and both are kept.

| t (days) | Settlement (mm) | t (days) | Settlement (mm) | t (days) | Settlement (mm) |
|---|---|---|---|---|---|
| 27 | 2 | 1059 | 297 | 5466 | 752 |
| 36 | 11 | 1199 | 319 | 5812 | 776 |
| 52 | 44 | 1316 | 358 | 6278 | 804 |
| 76 | 69 | 1425 | 372 | 7017 | 845 |
| 84 | 74 | 1721 | 424 | 7360 | 867 |
| 146 | 104 | 2008 | 454 | 8078 | 897 |
| 324 | 154 | 2174 | 476 | 8589 | 917 |
| 449 | 179 | 2503 | 509 | 10046 | 969 |
| 558 | 192 | 2875 | 548 | 11026 | 999 |
| 674 | 214 | 3264 | 581 | 12896 | 1041 |
| 934 | 278 | 3640 | 619 | 13963 | 1065 |
|  |  | 3996 | 628 | 14612 | 1071 and 1087 (two readings) |
|  |  | 4385 | 669 | 15325 | 1090 |
|  |  | 4748 | 699 | 16294 | 1096 |
|  |  | 5048 | 719 |  |  |

These values agree with the text of Report 63, which gives about 0.06 m during construction, 0.75 m in 1972, 0.95 m after 25 years and 1.10 m in 2002 [X]. Report 29 (PDF p. 90) adds that the maximum settlement rate occurred about 10 m from the centre, which it attributes to horizontal drainage near the edge, and Report 63 notes that settlements in the upper layers have stopped while the lower layers still compress.

### Measured excess pore pressure profiles

Report 63 Fig. 22 gives excess pore pressure at the centre in 1971, 1982 and 2002, and the markers are in `digitised/skaedeby_areaIV_fig22_excess_pore_pressure.csv` [Dv]. The 1971 profile peaks at 20.2 kPa at 8.0 m, the 1982 profile at 13.4 kPa at 7.2 m, and the 2002 profile at 8.7 kPa at 4.7 m. Report 63 states that about 10 kPa of the fall from about 25 kPa to 7 to 8 kPa is due to the loss of load by submergence rather than to drainage [X, R63 PDF p. 43]. Hansbo (1960) Table 7 tabulates daily piezometric heads for 1957 and 1958 at piezometers P4, P6 and P8 (5.0 m and 8 m) in Area IV, but the OCR of that table is unreliable and I did not transcribe it, so it would need to be read from the page images (PDF pages 100 to 104).

### Back-fitted values from the sources

Mesri and Huvaj-Sarihan (2009) applied the Asaoka method to Area IV with H = 6 m (12 m doubly drained), Δt = 1000 days and β = 0.84, and obtained c_v = 0.93 m2/yr and an end-of-primary settlement of 107 cm, while the Casagrande construction at S50 = 53.5 cm gave c_v = 1.04 m2/yr [T, their Table 1, Fig. 5]. Larsson's CONMULT results with creep (Report 29 Fig. 45, PDF pp. 94 to 95) and without creep (Fig. 46) are plotted against the measurements but not tabulated.

## Case C. Haarajoki test embankment, section 35840 (no drains), 1997

### Sources

1. Finnish National Road Administration (FinnRA). *Competition to calculate settlements at the Haarajoki test embankment*, web pages last updated 3 Oct 2002 and 5 Feb 2003, https://www.tieh.fi/pailas/pailase.htm, with the competition programme at https://www.tieh.fi/pailas/pailase2.htm, the time-settlement chart https://www.tieh.fi/pailas/timese1.gif and the pore pressure chart https://www.tieh.fi/pailas/pwp1_new.gif. All files are saved in `haarajoki/`.
2. Yildiz, A., Karstunen, M. and Krenn, H. (2009). Effect of anisotropy and destructuration on behavior of Haarajoki test embankment. *International Journal of Geomechanics* 9(4), 153 to 168, doi:10.1061/(ASCE)1532-3641(2009)9:4(153). Open copy: https://strathprints.strath.ac.uk/13496/ (local: `Yildiz_Karstunen_Krenn_2009_Haarajoki_strathprints.pdf`).
3. Cudny, M. (2011). Numerical analysis of test embankment on soft ground using multi-laminate type model with destructuration. *Archives of Civil Engineering* LVII(1), doi:10.2478/v.10169-011-0004-6 (local: `Cudny_2011_ACE_Haarajoki_multilaminate.pdf`).
4. Supporting: Karstunen, M., Birmpilis, G. and Dijkstra, J. (2020). Developing soft soil engineering skills using "Class B" and "Class C" predictions. Proc. GEE2020, ISSMGE TC306, Athens (local `Karstunen_Birmpilis_Dijkstra_2020_GEE_Haarajoki.pdf`); Montgomery, J. and Karstunen, M. (2009). Modelling embankments with vertical drains: a comparison of numerical methods. Proc. 17th ICSMGE, pp. 1610 to 1613, doi:10.3233/978-1-60750-031-5-1610; Aalto, A., Vepsäläinen, P. and Ravaska, O. (2005), see Case D.

### Geometry, loading and drainage

The embankment is 100 m long, of which 50 m (centred on station 35840) has no ground improvement and 50 m (station 35880) has prefabricated vertical drains at 1 m spacing to 15 m [X, FinnRA programme Sect. 3.1; Yildiz]. It is 2.9 m high according to the text of Yildiz et al. and 3.0 m according to their Fig. 6 and Cudny, with an 8 m crest and 1:2 slopes, so the base is about 20 m wide [X, C]. The fill unit weight measured during construction averaged 21 kN/m3 [X, FinnRA main page], so the nominal centre-line load is about 61 to 63 kPa [C]. A geotextile was placed at the base [X, Cudny]. Yildiz Fig. 6 is a vector chart and gives the construction schedule exactly [Dv]: 0.5 m placed between day 0 and day 5, a pause to day 21, then five 0.5 m lifts each placed over 2 days with 1 day between lifts, reaching 1.0 m at day 23, 1.5 m at day 26, 2.0 m at day 29, 2.5 m at day 32 and 3.0 m at day 35. Montgomery and Karstunen describe the same sequence for the drained half, with a 0.6 m working platform placed over a week. The FinnRA settlement chart starts at 1 Aug 1997 with zero settlement, but no source ties day 0 of the schedule to a calendar date, so aligning the two origins is an assumption [A]. The early FinnRA readings (57 mm on day 19) suggest that the 1 Aug origin may fall a few days after the start of the first lift, so the alignment is worth a sensitivity check.

The ground water table is at the surface [X, Yildiz et al. 2009; Karstunen et al. 2020], and Cudny reports small negative excess pore pressures of −3 to −10 kPa in the deposit before construction [X]. The 2 m dry crust is heavily overconsolidated and the soft clay continues to 22 m in Yildiz Table 2, while their text says 22.2 m of soft clay below the crust, Karstunen et al. (2020) say about 20 m of clay over about 3 m of highly permeable till on bedrock, and Amavasai et al. (2015) say 18 m of soft clay over silt and till. Yildiz et al. state that the silt and till below the clay are permeable and drained both the surface and the base in their FE model [X], so drainage at both boundaries is sourced but the clay thickness is uncertain by about ±2 m.

### Layer parameters, Yildiz et al. (2009) Tables 2 and 3

All values are printed in the tables [T]. λ and κ are Modified Cam Clay slopes in e versus ln p' space, POP is the pre-overburden pressure in kPa (σ'p − σ'v0), and the vertical stresses were computed by the authors with the water table at the surface. The source does not tabulate permeability by layer. It says the values came from vertical and horizontal CRS tests reported by Näätänen et al. (1998) and that k was reduced with void ratio as log(k/k0) = Δe/c_k with c_k = 0.5 e0. The only printed permeabilities I found are Cudny's two FE values: k = 6.5e-3 m/day (7.5e-8 m/s) in both directions in the crust, and k_x = 7.0e-4 m/day with k_y = 4.5e-4 m/day (5.2e-9 m/s vertical) in the soft clay [T, Cudny Table 1].

| Layer | Depth (m) | γ (kN/m3) | e0 | POP (kPa) | λ | κ | φ' (°) | ν' | M | Note |
|---|---|---|---|---|---|---|---|---|---|---|
| 1 | 0.0 to 1.0 | 17.0 | 1.4 | 76.5 | 0.12 | 0.006 | 36.9 | 0.35 | 1.50 | dry crust |
| 2 | 1.0 to 2.0 | 17.0 | 1.4 | 60.0 | 0.21 | 0.009 | 36.9 | 0.35 | 1.50 | dry crust |
| 3a | 2.0 to 3.0 | 14.0 | 2.9 | 38.0 | 1.33 | 0.033 | 28.8 | 0.18 | 1.15 | soft clay |
| 3b | 3.0 to 4.0 | 14.0 | 2.9 | 34.0 | 1.33 | 0.033 | 28.8 | 0.18 | 1.15 | soft clay |
| 3c | 4.0 to 5.0 | 14.0 | 2.9 | 30.0 | 1.33 | 0.033 | 28.8 | 0.18 | 1.15 | soft clay |
| 4 | 5.0 to 7.0 | 14.0 | 2.8 | 24.0 | 0.96 | 0.037 | 27.7 | 0.10 | 1.10 | soft clay |
| 5 | 7.0 to 10.0 | 15.0 | 2.3 | 21.0 | 0.65 | 0.026 | 27.0 | 0.10 | 1.07 | soft clay |
| 6 | 10.0 to 12.0 | 15.0 | 2.2 | 28.5 | 1.16 | 0.031 | 27.0 | 0.28 | 1.07 | soft clay |
| 7 | 12.0 to 15.0 | 15.0 | 2.2 | 33.5 | 1.06 | 0.033 | 28.8 | 0.28 | 1.15 | soft clay |
| 8 | 15.0 to 18.0 | 16.0 | 2.0 | 17.0 | 0.45 | 0.026 | 36.9 | 0.28 | 1.50 | soft clay |
| 9 | 18.0 to 22.0 | 17.0 | 1.4 | 1.0 | 0.10 | 0.009 | 36.9 | 0.28 | 1.50 | stiffer clay |

Cudny's own two-layer set is γ = 17 kN/m3, κ* = 0.004, λ* = 0.070 for the crust (0 to 2 m) and γ = 15 kN/m3, κ* = 0.012, λ* = 0.111 for the soft soil (2 to 22 m) [T], where the starred values are modified indices in ε versus ln p'. The site has a sensitivity of 20 to 55, water contents of 67 to 112 %, an organic content of 1.4 to 2.2 % and undrained strength of 15 to 42 kPa [X, Yildiz; Cudny].

### Secant m_v for the actual load, derived by me

These values are not in any source [C]. They use σ'v0 from the Table 3 unit weights with the water table at the surface, σ'p = σ'v0 + POP, Δe = κ ln(σ'p/σ'v0) + λ ln(σ'f/σ'p), and ε = Δe/(1 + e0), so they treat the MCC λ and κ as if they applied to vertical stress, which is an approximation. The second Δσ column uses the Osterberg (1957) centre-line factor for a symmetric embankment with a 4 m half crest, 6 m slope width and q = 63 kPa.

| Layer | σ'v0 (kPa) | σ'p (kPa) | m_v for Δσ = 63 kPa (m2/MN) | Δσ Osterberg (kPa) | m_v for Osterberg Δσ (m2/MN) |
|---|---|---|---|---|---|
| 1 | 3.6 | 80.1 | 0.12 | 63.0 | 0.12 |
| 2 | 10.8 | 70.8 | 0.17 | 62.6 | 0.16 |
| 3a | 16.5 | 54.5 | 2.21 | 61.6 | 2.16 |
| 3b | 20.7 | 54.7 | 2.43 | 59.7 | 2.34 |
| 3c | 24.9 | 54.9 | 2.66 | 57.3 | 2.52 |
| 4 | 31.1 | 55.1 | 2.23 | 53.2 | 2.12 |
| 5 | 43.1 | 64.1 | 1.63 | 46.1 | 1.48 |
| 6 | 56.1 | 84.6 | 2.03 | 40.0 | 1.25 |
| 7 | 69.1 | 102.6 | 1.39 | 34.9 | 0.25 |
| 8 | 86.1 | 103.1 | 0.90 | 30.1 | 0.65 |
| 9 | 109.8 | 110.8 | 0.29 | 25.7 | 0.33 |

The one-dimensional final settlement is about 1.8 m with the full 63 kPa at all depths and about 1.1 m with the Osterberg stresses [C], whereas the measured centre-line settlement was 0.46 m after 5.2 years and still rising, and the MCC finite-element run of Yildiz et al. gave 0.33 m after 5 years. The stress distribution therefore controls this case, and the layered one-dimensional model can only be applied here with depth-varying initial excess pore pressure.

### Measured centre-line settlement, section 35840

The FinnRA chart is a raster GIF made in Excel, digitised by the centroid of the yellow centre-line triangles [Dr, `scripts/haarajoki_digitise.py`]. The axis gives 4.1 days and 1.7 mm per pixel, so the accuracy is about ±4 days and ±2 mm, and the last point reads 458.9 mm against the value of 459 mm printed on the chart. Aalto et al. (2005) quote about 320 mm at this point after two years, which matches 317 mm at day 754.

| Date | t from 1 Aug 1997 (days) | Settlement (mm) |
|---|---|---|
| 1997-08-01 | 0 | 0 |
| 1997-08-13 | 12 | 23.5 |
| 1997-08-20 | 19 | 57.0 |
| 1997-08-30 | 29 | 75.5 |
| 1997-09-03 | 33 | 85.6 |
| 1997-09-24 | 54 | 107.4 |
| 1997-10-27 | 87 | 132.6 |
| 1997-12-23 | 144 | 169.5 |
| 1998-02-23 | 206 | 196.3 |
| 1998-05-21 | 293 | 224.8 |
| 1998-08-19 | 383 | 243.3 |
| 1998-11-30 | 486 | 266.8 |
| 1999-02-21 | 569 | 285.2 |
| 1999-05-22 | 659 | 302.0 |
| 1999-08-25 | 754 | 317.1 |
| 2000-02-22 | 935 | 351.5 |
| 2000-08-22 | 1117 | 373.3 |
| 2001-02-23 | 1302 | 398.5 |
| 2001-08-23 | 1483 | 415.3 |
| 2002-09-23 | 1879 | 458.9 |

The same chart also gives settlement 4 m and 9 m left and right of the centre line, and timese2.gif gives the drained section 35880, which reached 785 mm.

### Measured pore pressure, station 35837 (centre line)

The FinnRA chart pwp1_new.gif shows total pore pressure, not excess, at 2, 4, 7, 10 and 15 m, with new piezometers at 2.4, 4.5 and 10.5 m from October 2000 [Dr, `digitised/haarajoki_35837_CL_total_pore_pressure.csv`]. The first readings, plotted at 8 Aug 1997 but taken on 27 May 1997 before construction, are 20, 36, 68, 101 and 155 kPa at 2, 4, 7, 10 and 15 m. Subtracting them gives peak excess pressures of about 13 kPa at 4 m, 19 to 24 kPa at 7 m, 27 to 30 kPa at 10 m and 28 to 30 kPa at 15 m (the lower values come from the digitised clusters, which merge the overlapping early markers, and the upper values from the chart read by eye), falling to about 13, 12, 12 and 10 kPa by May 1999 [C, ±2 kPa]. The FinnRA page states that the 2 m reading at station 35840 and all 24-month readings were judged unreliable and rejected [X], and the 2 m record on this chart is erratic.

### Comparison values from the sources

Yildiz et al. (2009) Fig. 7 compares the observed centre-line settlement with plane-strain FE predictions, and their text gives 0.46 m measured after about 5 years against 0.33 m (MCC), 0.43 m (S-CLAY1) and 0.49 m (S-CLAY1S) [X]. They note that calculated excess pore pressures exceed the measured values at 4 and 7 m, which they attribute partly to laboratory permeability being lower than field permeability [X]. The original competition results (FinnRA answ1.xls and answ2.xls in `haarajoki/`) give the Class A predictions, which ranged from 120 to 1800 mm against 320 and 500 mm measured after two years at the two sections (Aalto et al. 2005).

## Case D. Murro test embankment, Finland, 1993 (partly documented, not recommended as a main case)

Aalto, A., Vepsäläinen, P. and Ravaska, O. (2005). Settlement calculation with stress-dependent parameters. Proc. 16th ICSMGE, Osaka, pp. 1007 to 1010, doi:10.3233/978-1-61499-656-9-1007 (local: `Aalto_Vepsalainen_Ravaska_2005_ICSMGE_Murro_settlement.pdf`). The paper gives a 13-layer table [T] with unit weight γt, water content w and permeability at zero strain k0 (in m/year), based on Koskinen et al. (2002, Finnra report), and states that layer 1 (0 to 1.6 m) is overconsolidated with σ'c = 80 kPa and M = 10,000 kPa while layers 2 to 13 are normally consolidated [X]. The compressibility is not measured per layer in this source but obtained from a correlation, with the Ohde-Janbu modulus number m = −0.08 σ'c + B(w), where B = 7.94/w for w ≤ 55 %, B = 10.6w² − 27.6w + 26.4 for 55 % < w < 112 % and B = 8.8 for w ≥ 112 % (w as a fraction), and the stress exponent β = 0.63 ln m − 1.59 [X, Eqs. 5 to 7; the OCR of these equations was checked for continuity at w = 55 % and 112 %]. The permeability falls with strain as k = k0 (1 − ε)^α with α = 9 [X].

| Layer | Bottom depth (m) | Soil | γt (kN/m3) | w (%) | k0 (m/yr) |
|---|---|---|---|---|---|
| 1 | 1.6 | clay, OC | 16.2 | 50 | 0.22 |
| 2 | 3.0 | clay, NC | 15.6 | 70 | 0.21 |
| 3 | 4.7 | clay, NC | 14.5 | 90 | 0.19 |
| 4 | 6.7 | clay, NC | 14.5 | 90 | 0.13 |
| 5 | 8.3 | clay, NC | 15.1 | 80 | 0.095 |
| 6 | 10.0 | clay, NC | 15.1 | 70 | 0.095 |
| 7 | 11.5 | clay, NC | 15.5 | 70 | 0.095 |
| 8 | 13.2 | clay, NC | 15.5 | 65 | 0.095 |
| 9 | 15.0 | clay, NC | 15.5 | 65 | 0.095 |
| 10 | 17.0 | clay, NC | 16.0 | 55 | 0.095 |
| 11 | 19.0 | clay, NC | 16.0 | 55 | 0.095 |
| 12 | 21.0 | clay, NC | 16.0 | 55 | 0.095 |
| 13 | 23.0 | clay, NC | 16.0 | 50 | 0.095 |

The embankment is 2.0 m high with a 10 m by 30 m crest, 1:2 slopes and fill unit weight 20 kN/m3, built in 18 days, and the water table is at 1.6 m. The top of layer 1 and the base of layer 13 are permeable [X]. The observed centre-line settlement in their Fig. 6 was extracted from the vector chart [Dv, ±3 mm, `digitised/murro_CL_observed_settlement.csv`] and reaches 398 mm at 1.0 yr, 508 mm at 2.1 yr, 598 mm at 3.1 yr, 700 mm at 5.4 yr and 862 mm at 10.5 yr. I do not recommend Murro as a main case for three reasons: the 18 m by 38 m base sits on 23 m of clay so the load is strongly three-dimensional, the compressibility comes from a regional correlation rather than tests on these layers, and the detailed tests (Koskinen et al. 2002; Karstunen et al. 2005, Int. J. Geomech. 5(2):87 to 97; Karstunen and Yin 2010, Géotechnique 60(10):735 to 749, doi:10.1680/geot.8.P.027) are behind paywalls and were not read.

## Cases checked and rejected or not completed

| Candidate | Outcome | Reason |
|---|---|---|
| Väsby test fill (Chang 1981; Larsson and Mattsson) | used as Case A | Väsby and Lilla Mellösa are the same SGI test field |
| Skå-Edeby untreated area (Hansbo 1960; Holtz and Broms 1972; Larsson 1986) | used as Case B | Holtz and Broms (1972, ASCE Purdue conference) is paywalled and was not read, but the SGI reports cover the same data |
| Murro (Karstunen and Yin 2010; Koskinen et al.) | partial, Case D | geometry strongly three-dimensional; Géotechnique and IJG papers and the Finnra report not accessible; compressibility only by correlation in the open source |
| Haarajoki no-drain section (Aalto 1998; Yildiz et al. 2009) | used as Case C | per-layer permeability not tabulated in any open source found; Näätänen et al. (1998) and Aalto (1998) were not accessible |
| Ballina embankment (Kelly et al. 2018) | rejected | the open paper (Barron et al. 2022, ICSMGE Sydney, local copy) describes the test embankment as installed with PVDs and instrumented in the PVD-improved part; I did not find an open source for any unimproved section, and Kelly et al. (2018, Computers and Geotechnics) is paywalled |
| Lilla Mellösa drained fill, Skå-Edeby Areas I to III, Haarajoki 35880 | rejected | vertical drains present |
| Skå-Edeby test embankment of 1961 (Report 63 Sect. 3.3) | not used | 4 m crest, 1.5 m high, 40 m long, so strongly two- and three-dimensional; depth markers stopped in 1981 |
| SGI Report 71 (Larsson 2007, in Swedish, local copy) | downloaded, not processed | it updates the same Swedish records and may contain later readings; worth checking before the paper is final |
| Saint-Alban, Gloucester, Bothkennar, Bangkok/AIT no-drain embankments, Kansai reclamation | not checked in depth | time spent on the cases above; Saint-Alban and Bothkennar trial embankments were built mainly as stability or failure tests, which I recall but did not verify in this session |
| Zotero library | searched | no items on Murro, Skå-Edeby, Väsby or Haarajoki; the only embankment items are PVD or reinforced-embankment papers |

## Files in this folder

| Path | Content |
|---|---|
| `SGI_Report13_Chang_1981_Vasby.pdf` | Chang (1981), Table 1 on PDF page 93, Fig. 16 on page 46, Fig. 51 on page 106 |
| `SGI_Report29_Larsson_1986_Consolidation_soft_soils.pdf` | Larsson (1986), Fig. 30 on PDF page 72, Fig. 44 on page 92 |
| `SGI_Report63_Larsson_Mattsson_2003.pdf` | vector Figs. 5 to 7 (Lilla Mellösa, PDF pages 24 to 25) and 19, 22 (Skå-Edeby, pages 41 and 44) |
| `SGI_Proc18_Hansbo_1960_SkaEdeby.pdf` | Hansbo (1960), Area IV Figs. 39, 50, 56, 66, 78 and Table 7 |
| `SGI_Report71_Larsson_2007_Langtidsobservationer.pdf` | Swedish update, not processed |
| `Yildiz_Karstunen_Krenn_2009_Haarajoki_strathprints.pdf`, `Cudny_2011_ACE_Haarajoki_multilaminate.pdf` | Haarajoki parameters |
| `haarajoki/` | FinnRA web pages, charts (timese1.gif = 35840, timese2.gif = 35880, pwp1_new.gif, pwp2_new.gif), competition answer sheets |
| `Mesri_HuvajSarihan_2009_...`, `Aalto_Vepsalainen_Ravaska_2005_...`, `Karstunen_Birmpilis_Dijkstra_2020_...`, `Montgomery_Karstunen_2009_...`, `Degago_Grimstad_2016_...`, `Chalmers_2015_...`, `Barron_etal_2022_...` | supporting papers |
| `digitised/*.csv` | all extracted series with provenance headers |
| `digitised/derived_params_output.txt` | output of `scripts/derived_params.py` (Boussinesq and Osterberg factors, secant m_v and c_v) |
| `figures_rendered/` | page images of every source table and figure used, for checking the readings |
| `scripts/` | `export_csv.py` (vector extraction, Report 63), `haarajoki_digitise.py` (raster), `derived_params.py` (derived quantities) |
