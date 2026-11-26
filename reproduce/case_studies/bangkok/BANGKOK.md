# Bangkok clay field case without vertical drains: RTN Dockyard (Pom Prachul) test embankment, no-drain section

Compiled 13 Oct 2026. Outcome: **option (a)**. A true no-drain section on soft Bangkok clay is documented in open-access sources with stratigraphy, loading history, centreline settlement and pore pressure, but the open sources give **no per-layer c_v, k, m_v, e0, Cc/Cr or preconsolidation pressure**, and the authors themselves state that the no-drain section was **hydraulically contaminated by the adjacent sand-drain section**. The case can be used as a field illustration, but it is weak as a quantitative check of a one-dimensional layered solution (see Section 7).

Provenance tags used below: **[T]** table in source, **[X]** stated in text, **[D]** digitised from a named figure, **[R]** derived by arithmetic from [X]/[D] values (calculation shown), **[A]** assumed or surrogate, not from this site.

## 1. Sources

1. Balasubramaniam, A.S. (2021). Large scaled field tests on soft Bangkok clay (Lecture). *Soils and Rocks* 44(4): e2021069921. https://doi.org/10.28927/SR.2021.069921 . Open access, saved as `Balasubramaniam_2021_SoilsRocks.pdf` (text in `b21.txt`). Primary source used for all numbers: Sec. 1.2 (pp. 4-8), Figs. 2a-c, 4a-b, 5, 6, 7, 8.
2. Balasubramaniam, A.S., Huang, M., Bolton, M., Oh, E., Bergado, D.T., Phienwej, N. (2007). Interpretation and analysis of test embankments in soft clays with and without ground improvement. *Proc. 16th Southeast Asian Geotechnical Conference*, Kuala Lumpur, SEAGS. Griffith repository copy: https://research-repository.griffith.edu.au/server/api/core/bitstreams/8043fe18-9411-563b-9229-d95950a1a98b/content . Saved as `Balasubramaniam_etal_Griffith_TestEmbankments.pdf`. Same RTN text and Figs. 2a-c, 4-8 as source 1 (earlier publication of the same data).
3. Balasubramaniam, A.S. Analysis of test embankments in soft clays with and without ground improvement (keynote slides, SEAGS). https://seags.ait.asia/wp-content/uploads/kl-lecture-final.pdf . Saved as `Balasubramaniam_SEAGS_KL_lecture.pdf`. Slides repeat the RTN figures, no extra parameters.

The original RTN/AIT report on the 1975-77 trial is not cited in either paper and was not found online.

## 2. Site and embankment

- Location: Royal Thai Navy (RTN) Dockyard, Pom Prachul, mouth of the Chao Phraya River, Samut Prakan province, about 20 km south of Bangkok [X]. Work began 1975, trial 1975-1977 [X].
- Embankment: 90 m long, 33 m wide, 2.35 m high including a 0.35 m sand blanket, built in two stages [X]. Plan width 33.8 m and inner (crest) width 18.0 m [D, Fig. 2a]. Cross-section widths from Fig. 2b, toe to toe: 3.0 + 1.8 + 8.0 + 1.5 + 16.0 + 1.5 + 4.0 + 1.8 + 3.0 m, with a 16.0 m stage-2 crest [D, Fig. 2b].
- Elevations [D, Fig. 2b]: original ground and water table EL 1.25 m, top of sand blanket EL 1.6 m, top of stage 1 EL 2.7 m, top of stage 2 EL 3.6 m. A permeable membrane lies under the blanket.
- Three sections side by side along the 90 m axis [X, D Fig. 2a]: sand wicks at 1.5 m spacing (27.5 m long), sand wicks at 2.5 m spacing (25.0 m), **no sand drains (37.5 m)**. Sand wicks were 0.05 m diameter, 17 m long, installed by a closed-end 75 mm casing (displacement method) [X]. The no-drain centreline instrument line lies 15.0 m from the boundary with the 2.5 m-drain section [D, Fig. 2a].
- Instruments: 166 piezometers, 47 active settlement plates, surface and subsurface (2.5, 5.0, 7.5, 10.0 m) settlement points, three hydrostatic profile gauges, eleven magnetic plates, three inclinometers per section [X].

## 3. Stratigraphy (Fig. 2c, "General properties of Pom Prachul clay at RTN Dockyard site")

Layer boundaries are drawn in the soil-profile column of Fig. 2c and read to about +-0.1 m [D]. Property ranges are read from the plotted points, to about +-5 % water content, +-0.3 kN/m3 and +-1.5 kPa [D].

| Layer | Depth (m) | w_n (%) | LL (%) | PL (%) | Bulk unit weight (kN/m3) | Vane s_u (kPa), mean of 12 tests | Cone q_c (kPa) |
|---|---|---|---|---|---|---|---|
| Weathered clay (crust) | 0.0-1.5 | 80-85 | 95-100 | 30-40 | no point plotted above 1.5 m | 12 (at 1 m) | 250-300 |
| Very soft clay | 1.5-3.0 | 100-150 | 100-115 | 35-40 | 13.8-14.5 | 9-12 | 200-280 |
| Soft clay | 3.0-8.0 | 50-75 | 65-90 | 20-30 | 14.8-16.0 | 12-21 | 300-580 |
| Soft to medium soft clay | 8.0-17.0 | 35-85 (decreasing below 14 m) | 55-110 | 20-40 | 14.8-16.0 above 14 m, 16.3-17.3 below 14 m | 24-38 | 600-1,200 |
| Stiff clay | below 17.0 | not given | not given | not given | not given | UU 47 at 17.2 m | about 1,900 at 17.2 m |

All entries are [D] from Fig. 2c. Sensitivity (vane) is 3.6-5.4 [D]. Fig. 2b labels the profile "Soft clay 17 m" over "Stiff clay" [D].

- **Water table**: drawn at EL 1.25 m, the original ground surface [D, Fig. 2b]. The observation well and dummy piezometers at 7.5 m read 66-80 kPa before and during the test [D, Fig. 4a], close to hydrostatic from the surface (7.5 x 9.81 = 73.6 kPa [R]).
- **Piezometric drawdown (underdrainage)**: away from the embankment the pore pressure is hydrostatic down to about 7.5-8 m and falls below hydrostatic beneath that, owing to deep-well pumping [X; D, Fig. 4b]. At 14.0 m depth the far-field drawdown is about 134 - 105 = 29 kPa (hydrostatic 134 kPa, measured about 105 kPa at 17-20 m from the east toe) [D, Fig. 5]. In profile Fig. 4b, the 1976-77 piezometric line departs from hydrostatic below about 9 m and is roughly constant at about 95-100 kPa between 12.5 and 15 m [D].
- **Base drainage**: the soft deposit rests on stiff clay at 17 m [D, Figs. 2b, 2c]. The sources do not give the depth of the first Bangkok sand, the head in it, or k of the stiff clay. The far-field drawdown profile means the base of the soft clay was a draining boundary at a depressed head (downward seepage) before loading, and the authors state that the sand wicks recharged this drawdown to hydrostatic beneath and up to 15-20 m beyond the drained sections [X, Fig. 5]. **The base condition beneath the no-drain plate is therefore uncertain: partially drained to a depressed head, partly recharged by the neighbouring drains.** Any 1-D model must treat it as an assumption [A].

## 4. Consolidation parameters: what is and is not available

**Not given in any accessible source for this site:** c_v, c_h, k, m_v, e0, Cc, Cr (or CR, RR), sigma'_p or OCR per layer. The 2021 paper says only that six oedometer series (Lever-arm SC and SI, Anteus AC, Bishop BC; 24 h increments, load increment ratio 1, SI with small increments for sigma'_p) were run from 1 to 16 m [X], and shows the resulting computed primary-consolidation settlement profiles (Fig. 8), not the parameters.

Values the source does give that bear on parameters:

| Item | Value | Tag |
|---|---|---|
| Computed immediate surface settlement, stage 1 | 36 mm | [X] (elastic theory, E_u from CK0U triaxial) |
| Computed immediate surface settlement, stage 2 | 115 mm | [X]; profile in Fig. 7: negligible below 11 m [D] |
| Computed final primary consolidation settlement at surface, full 40 kPa load | about 820-1,200 mm, depending on test series (AC, BC, SC, SI) | [D, Fig. 8], +-30 mm |
| "Observed" settlement profile in Fig. 8 | about 880 mm at surface, 1.5 m-drain section, primary consolidation not complete | [X, D Fig. 8] |
| Field c_v, back-fitted | not reported | none |

Surrogate parameters if a model run is wanted anyway [A, different site]: the Suvarnabhumi profile of Saowapakpiboon et al. (2010), Geotextiles and Geomembranes 28(1) 1-11, Tables 3 and 5, already coded in `/Users/sompoteyouwai/ENV2/Terzaghi/pvd/scripts/case_sbia.py` (CR 0.30-0.50, RR = CR/10, sigma'_vm 37-110 kPa, laboratory c_v 1.0-1.6 m2/yr). That site is about 25 km north of Pom Prachul and has a thinner (about 15 m) soft layer, so these values are surrogates only and must not be reported as RTN data.

## 5. Loading history

Text values [X]: sand blanket 0.35 m = 5.5 kPa; stage 1 placed in 25 days, 1.1 m of fill = 19 kPa, cumulative 24.5 kPa; waiting period 60 days; stage 2 raised to 2.35 m (including blanket) over about one month; monitoring continued for a total of ten months. The final stress is not stated in the text but is drawn at 40 kPa in Figs. 4a and 6 [D].

Implied fill unit weights [R]: blanket 5.5 / 0.35 = 15.7 kN/m3; stage 1 fill 19 / 1.1 = 17.3 kN/m3; stage 2 fill (40 - 24.5) / 0.9 = 17.2 kN/m3, using the digitised 40 kPa.

Time history (vertical stress increment at the surface, time axis of Fig. 6; day 0 is not linked to a calendar date) [D, Fig. 6 and Fig. 4a, read to +-2 days and +-1 kPa]:

| Day | Stress increment (kPa) | Event |
|---|---|---|
| 80 | 0 | start of sand blanket |
| 86 | 5 | blanket complete (text 5.5 kPa) |
| 99 | 5 | start of stage 1 ramp (dashed "Start 1st stage" marker at about day 95) |
| 119 | 25 | end of stage 1 (text: 24.5 kPa, 25 days) |
| 189 | 25 | start of stage 2 (text: 60-day wait; 119 + 60 = 179, the figure shows about 189) |
| 216 | 40 | end of stage 2 |
| 300 | 40 | end of plotted record |

The embankment is 16-18 m wide at the crest over a 17 m soft layer, so the width-to-depth ratio is about 1, and the 1-D (infinite-load) assumption overstates the stress below about 8 m. The source does not tabulate the stress increment with depth.

## 6. Measured response, no-drain section

### 6.1 Centreline surface settlement, plate S4 (no sand drains)

Source: Fig. 6 of source 1 ("Typical settlement point readings at RTN Dockyard"), same as Fig. 6 of source 2. Digitised from marker centres on a 300 dpi render (`fig/fig6_crop.png`), axis calibration 4.42 px/day and 11.1 px/cm. Reading accuracy +-2 days and +-1 cm, limited by the low-resolution raster in the source. File: `rtn_S4_settlement_digitised.csv`.

| Day | Settlement S4 (cm) |
|---|---|
| 60 | 0.0 |
| 93 | 3.8 |
| 116 | 14.8 |
| 134 | 25.2 |
| 169 | 31.3 |
| 202 | 35.8 |
| 232 | 39.9 |
| 250 | 42.1 |
| 272 | 44.8 |

For comparison on the same figure [D]: S10 (2.5 m drains) reads about 20 cm at day 139, 28.5 cm at day 188 and 42 cm at day 263, and S16 (1.5 m drains) reads about 37 cm at day 182 and 70 cm at day 274. **The no-drain plate S4 settles as much as, or slightly more than, the 2.5 m-drain plate S10 throughout**, which the authors attribute to lateral drainage into the adjoining drained section [X].

### 6.2 Pore pressure at 7.5 m, piezometer P13 (no sand drains)

Source: Fig. 4a, absolute pore pressure, digitised (`fig/fig4a_crop.png`), accuracy +-2 days and +-1.5 kPa. File: `rtn_P13_porepressure_digitised.csv`. The pre-loading reading scatters between 78 and 87 kPa (days 20-98), while the observation well reads 66-80 kPa.

| Day | u, P13 (kPa) |
|---|---|
| 84 | 79.0 |
| 98 | 82.2 |
| 116 | 95.0 |
| 129 | 98.0 |
| 156 | 98.0 |
| 189 | 95.0 |
| 215 | 110.5 |
| 239 | 117.7 |
| 266 | 116.2 |
| 289 | 115.5 |

Relative to the pre-loading level of about 79-82 kPa [D], P13 rises by about 16 kPa under the 20 kPa stage-1 increment, falls by about 3 kPa during the 70-day wait, and rises by a further 22 kPa under the 15 kPa stage-2 increment, after which it stays near 115-118 kPa with no measurable dissipation over the last 75 days [R from D]. P27 (2.5 m drains) and P41 (1.5 m drains) at the same depth fall by about 6 and 10 kPa over the same period [D]. The excess pressure at 7.5 m under the no-drain section is close to the full applied increment at day 290.

## 7. Assessment for a layered 1-D consolidation paper

The case gives a real no-drain record on soft Bangkok clay, but three problems limit it. First, the authors state that the 2.5 m-drain section, with no gap between sections, recharged and drained the no-drain section laterally over about 15 m, and plate S4 is only 15 m from that boundary, so the S4 record is not a 1-D no-drain response. Second, none of the accessible sources gives c_v, m_v or sigma'_p per layer, so any 1-D prediction would rest on surrogate parameters and could not be called a blind check. Third, the record covers only about 190 days after the first fill, the computed immediate settlement (115 mm at the end of stage 2) and lateral spreading of a 2.35 m fill on 9-12 kPa very soft clay are a large share of the 45 cm, and P13 shows almost no dissipation at 7.5 m, so most of the measured S4 settlement probably comes from immediate deformation and the drained near-surface zone rather than from 1-D consolidation through the 17 m layer. A layered solution with laboratory c_v of about 1-2 m2/yr will therefore under-predict S4 strongly, and the mismatch would reflect the test layout rather than the theory. The base boundary (stiff clay over pumped aquifers, partly recharged by the drains) also has to be assumed.

## 8. Candidates checked and rejected or not obtained

| Candidate | Status and reason |
|---|---|
| Nong Ngu Hao (SBIA) Embankments I and II, Moh, Brand and Nelson (1973), AIT Research Report to Northrop Airport Development Corp. | True no-drain embankments (I built to failure at 3.4 m; II at 0.5-2.9 m and 2.9 m constant) [X, source 1], so the best physical candidate. The report is unpublished grey literature, not online; the later lectures give no settlement data or parameters for it. Not obtained. |
| Bangkok-Siracha highway sand-drain test, Eide (1977), Proc. Int. Symp. Soft Clay, Bangkok, pp. 122-137 | Had drained and undrained sections, but source 1 quotes only one number (both settling about 0.0025 m/month after one year); 2.2 m fill with five slip failures and 8 m berms, so not 1-D. The Eide paper is not online. Rejected. |
| Bangna-Bangpakong highway, Bergado, Ahmed, Sampaco and Balasubramaniam (1990), J. Geotech. Eng. 116(1) 136-155, https://doi.org/10.1061/(ASCE)0733-9410(1990)116:1(136) | Highway embankments on soft Bangkok clay without drains, time-settlement for more than 30 sections, back-figured c_v (c_v,field / c_v,lab = 26), E_u/s_u = 150, E'/s_u = 15 (abstract). Probably the strongest no-drain dataset for a 1-D check, but paywalled (ASCE; academia.edu copy returns 403). **Recommended next step: obtain the PDF through the KMUTT library.** |
| SBIA PVD test embankments TV1-TV3, Bergado et al. (2002) Can. Geotech. J. 39 304-315, https://doi.org/10.1139/t01-100 ; Saowapakpiboon et al. (2010) | All sections have PVDs, and the three embankments were separated with no no-drain reference [X, source 1]. Option (b) only, and the PVD case already exists in `../../pvd/`. Rejected. |
| SBIA 1983 sand-drain and vacuum trials, Moh et al. (1987), 9th SEAGC, pp. 287-296 | All three test sections had sand drains (2 m and 2.4 m spacing) [X, source 1]. Rejected. |
| AIT campus band drains vs granular piles, Bergado et al. (1990), Geotext. Geomembr. 9(3), https://doi.org/10.1016/0266-1144(90)90054-G | Both embankments treated; the abstract mentions only a "relative comparison with previous embankment performance on unimproved ground", with no data. Rejected. |
| AIT hexagonal wire-mesh reinforced embankment, Bergado et al. (2000) Can. Geotech. J. 37(6) 1209-1226, https://doi.org/10.1139/t00-065 ; AIT geotextile-reinforced embankments to failure (Bergado et al., Zotero 7G5MHWBE) | No drains, but steep reinforced walls loaded to failure or near failure, dominated by shear and lateral deformation. No PDF attached in Zotero. Rejected as not 1-D. |
| Deep soil mixing test embankments, Bergado et al. (1999), Ground Improvement 3(4) 145-162, https://doi.org/10.1680/gi.1999.030402 | Treated ground; Zotero entry has no PDF, and no untreated control section was confirmed. Not pursued. |
| Inverse analysis on improved Bangkok clay, Bergado et al. (1992), J. Geotech. Eng. 118(7) 1012-1030 | Improved (drained) ground; no PDF in Zotero. Rejected. |
| Muar flats (Malaysia) control embankments 3/2 and 6/6 | True untreated controls with full data, but the site is Malaysian marine clay, not Bangkok. Out of scope, though a possible substitute. |

## 9. Files in this folder

- `BANGKOK.md` (this file)
- `Balasubramaniam_2021_SoilsRocks.pdf`, `b21.txt` (text extract)
- `Balasubramaniam_etal_Griffith_TestEmbankments.pdf` (+ `.txt`), `Balasubramaniam_SEAGS_KL_lecture.pdf` (+ `.txt`)
- `rtn_S4_settlement_digitised.csv`, `rtn_P13_porepressure_digitised.csv`
- `fig/b21-01..08.png` (150 dpi pages of source 1), `fig/fig2b_crop.png`, `fig/fig2c_crop.png`, `fig/fig4a_crop.png`, `fig/fig6_crop.png` (300 dpi crops used for digitising)
