# ExCorr 2.0: statistics

Rows 62858. Valid values (`value_ok`: verdict kept, no duplicate, a percent efficiency, a structure, not retracted, no undefined polymer, not taken out by the final corrections) 58723, of every application class. In the default filter (`default_filter`: `value_ok`, compound in the test solution, bare metal, no second additive) 57040. Papers (DOIs) 2877 in all, 2739 with a valid value, 2593 in the default filter. Default filter: structures (InChIKey) 4451, compounds (`compound_key`) 4221, skeletons (`inchikey_skeleton`) 4006. Rows that repeat the values of an earlier paper (`repeats_values_of`): 273 in the default filter, in 41 pairs of papers.

Each table says which rows it counts: all rows, the valid values (`value_ok`) or the default filter.

## All rows: block and verdict

| source_block | added_from_source | confirmed | corrected | duplicate | excluded_recheck | mined_checked | not_in_source | suspicious | untested | All |
|---|---|---|---|---|---|---|---|---|---|---|
| cordata | 3077 | 0 | 0 | 1 | 0 | 0 | 0 | 112 | 0 | 3190 |
| excorr_added | 999 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 999 |
| excorr_v1 | 0 | 993 | 3980 | 171 | 27 | 0 | 79 | 2 | 563 | 5815 |
| mined | 0 | 0 | 0 | 0 | 0 | 51964 | 0 | 0 | 0 | 51964 |
| mined_search | 0 | 0 | 0 | 0 | 0 | 890 | 0 | 0 | 0 | 890 |
| All | 4076 | 993 | 3980 | 172 | 27 | 52854 | 79 | 114 | 563 | 62858 |

## Valid values: rows, papers, structures and compounds by block

| source_block | rows | papers | structures | compounds |
|---|---|---|---|---|
| cordata | 2906 | 95 | 178 | 169 |
| excorr_added | 982 | 150 | 278 | 278 |
| excorr_v1 | 4222 | 274 | 1046 | 1018 |
| mined | 49723 | 2353 | 3467 | 3319 |
| mined_search | 890 | 26 | 394 | 370 |

## Default filter: rows, papers, structures and compounds by block

| source_block | rows | papers | structures | compounds |
|---|---|---|---|---|
| cordata | 2651 | 92 | 177 | 168 |
| excorr_added | 982 | 150 | 278 | 278 |
| excorr_v1 | 4203 | 267 | 1043 | 1015 |
| mined | 48319 | 2216 | 3351 | 3217 |
| mined_search | 885 | 26 | 394 | 370 |

## Valid values: why a row is not in the default filter (the first reason that applies)

| reason | cordata | excorr_added | excorr_v1 | mined | mined_search | All |
|---|---|---|---|---|---|---|
| application not in_solution | 7 | 0 | 17 | 1136 | 0 | 1160 |
| in the default filter | 2651 | 982 | 4203 | 48319 | 885 | 57040 |
| second additive | 248 | 0 | 0 | 0 | 0 | 248 |
| substrate not bare_metal | 0 | 0 | 2 | 268 | 5 | 275 |
| All | 2906 | 982 | 4222 | 49723 | 890 | 58723 |

## Valid values: application and kind of substrate

| application | bare_metal | coated_metal | embedded | galvanic_couple | non_metal | All |
|---|---|---|---|---|---|---|
| in_coating | 0 | 62 | 0 | 0 | 0 | 62 |
| in_matrix | 0 | 0 | 98 | 0 | 0 | 98 |
| in_solution | 57288 | 167 | 26 | 60 | 22 | 57563 |
| pre_formed_film | 814 | 2 | 3 | 0 | 8 | 827 |
| vapour_phase | 173 | 0 | 0 | 0 | 0 | 173 |
| All | 58275 | 231 | 127 | 60 | 30 | 58723 |

## Default filter: base metal by block

| BaseMaterial | cordata | excorr_added | excorr_v1 | mined | mined_search | All |
|---|---|---|---|---|---|---|
| Ag | 0 | 0 | 0 | 81 | 0 | 81 |
| Al | 1282 | 16 | 1475 | 2555 | 126 | 5454 |
| Co | 0 | 0 | 0 | 31 | 0 | 31 |
| Cu | 189 | 24 | 221 | 4824 | 57 | 5315 |
| Fe | 915 | 942 | 1251 | 38906 | 208 | 42222 |
| In | 0 | 0 | 0 | 24 | 0 | 24 |
| Li | 0 | 0 | 0 | 6 | 0 | 6 |
| Mg | 265 | 0 | 1222 | 338 | 420 | 2245 |
| Mo | 0 | 0 | 0 | 7 | 0 | 7 |
| Ni | 0 | 0 | 0 | 376 | 0 | 376 |
| Pb | 0 | 0 | 0 | 54 | 0 | 54 |
| Sn | 0 | 0 | 0 | 77 | 0 | 77 |
| Ti | 0 | 0 | 0 | 68 | 0 | 68 |
| V | 0 | 0 | 0 | 22 | 0 | 22 |
| Zn | 0 | 0 | 34 | 947 | 74 | 1055 |
| other | 0 | 0 | 0 | 3 | 0 | 3 |
| All | 2651 | 982 | 4203 | 48319 | 885 | 57040 |

## Default filter: base metal, the class of a material (rows, papers, compounds)

| BaseMaterial | rows | papers | compounds |
|---|---|---|---|
| Fe | 42222 | 1908 | 3078 |
| Al | 5454 | 238 | 812 |
| Cu | 5315 | 331 | 466 |
| Mg | 2245 | 58 | 342 |
| Zn | 1055 | 55 | 127 |
| Ni | 376 | 14 | 33 |
| Ag | 81 | 5 | 12 |
| Sn | 77 | 5 | 7 |
| Ti | 68 | 6 | 11 |
| Pb | 54 | 6 | 13 |
| Co | 31 | 3 | 3 |
| In | 24 | 3 | 3 |
| V | 22 | 1 | 6 |
| Mo | 7 | 2 | 5 |
| Li | 6 | 1 | 1 |
| other | 3 | 1 | 3 |

## Default filter: alloy family (derived from the substrate strings)

| alloy_family | rows |
|---|---|
| mild steel | 26280 |
| carbon steel | 7049 |
| copper | 4267 |
| pipeline / OCTG steel | 4123 |
| aluminium | 2468 |
| steel (other) | 1383 |
| stainless steel | 1355 |
| iron | 1222 |
| zinc | 1055 |
| Al 6xxx | 801 |
| brass | 677 |
| Al 1xxx | 634 |
| Al alloy (other) | 586 |
| magnesium | 582 |
| Al 2xxx | 581 |
| Mg AZ31 | 421 |
| Ni | 376 |
| cast iron | 358 |
| reinforcing steel | 269 |
| Mg ZE41 | 250 |
| copper-nickel | 212 |
| Mg AM50 | 182 |
| Mg AZ91 | 180 |
| Al 5xxx | 179 |
| Fe-base metallic glass | 173 |
| bronze | 159 |
| Mg WE43 | 156 |
| Mg E21 | 139 |
| Al 3xxx | 131 |
| Mg AZ91D | 95 |
| Mg AZ31B | 83 |
| Ag | 81 |
| Sn | 77 |
| Al 7xxx | 74 |
| Ti | 68 |
| Mg MGCA | 58 |
| Pb | 54 |
| Mg alloy (other) | 46 |
| Co | 31 |
| In | 24 |
| V | 22 |
| Mg AZ61 | 16 |
| Mg AZ91E | 15 |
| Mg AM60 | 11 |
| Fe-base intermetallic | 10 |
| Mg AZ33 | 8 |
| Mo | 7 |
| Li | 6 |
| other | 3 |
| Mg AZ71 | 2 |

## Default filter: method

| Method | rows |
|---|---|
| weight loss | 18612 |
| potentiodynamic polarization | 18028 |
| impedance | 13702 |
| linear polarization resistance | 2503 |
| H2 evolution | 2425 |
| galvanostatic polarization | 606 |
| electrochemical frequency modulation | 561 |
| other | 440 |
| electrochemical noise | 63 |
| thermometric | 57 |
| (empty) | 23 |
| cyclic polarization | 20 |

## Default filter: active metal of the compound (`active_metal`, empty for organic compounds and alkali salts)

| active_metal | rows |
|---|---|
| Ce | 435 |
| Mo | 222 |
| Zn | 208 |
| Co | 175 |
| Fe | 168 |
| Cu | 138 |
| Ni | 113 |
| Sn | 103 |
| La | 91 |
| V | 75 |
| Cu;Sn | 70 |
| W | 69 |
| Cr | 65 |
| Ca | 32 |
| Cd | 29 |
| Ag | 25 |
| Nd | 25 |
| Al | 24 |
| Y | 24 |
| Mn | 20 |
| Gd | 18 |
| Ni;Sr | 16 |
| Ga | 15 |
| Pt | 10 |
| Mg | 9 |

## All rows: flags that take a row out of the valid values

| scope_flags | rows |
|---|---|
| out_method | 426 |
| out_theta | 298 |
| polymer_undefined | 225 |
| out_isomer | 87 |
| retraction_noted | 70 |
| out_blank | 42 |
| out_single | 1 |

## Default filter: medium family (derived)

| medium_family | rows |
|---|---|
| HCl | 32621 |
| H2SO4 | 10081 |
| NaCl | 6340 |
| HNO3 | 1449 |
| H2S/CO2 brine | 1344 |
| other | 845 |
| water | 660 |
| H3PO4 | 652 |
| Na2SO4 | 580 |
| NaOH | 470 |
| seawater | 287 |
| concrete pore solution | 255 |
| Na2CO3/NaHCO3 | 241 |
| HClO4 | 235 |
| KOH | 217 |
| formic acid | 106 |
| borate buffer | 104 |
| ammonia | 99 |
| acetic acid | 88 |
| biodiesel/fuel | 87 |
| citric acid | 82 |
| sulfamic acid | 59 |
| KCl | 48 |
| NH4Cl | 48 |
| HF | 28 |
| (empty) | 13 |
| oxalic acid | 1 |

## Default filter: inhibitor class

| inhibitor_class | rows |
|---|---|
| organic | 54842 |
| inorganic | 2198 |

## Default filter: filled condition fields

| index | filled | share |
|---|---|---|
| IE | 57040 | 100.0% |
| conc_mM | 56489 | 99.0% |
| conc_ppm | 56489 | 99.0% |
| Temperatue_Celsius | 51004 | 89.4% |
| duration_h | 41578 | 72.9% |
| pH | 4200 | 7.4% |
| medium_conc_M | 51882 | 91.0% |

## Default filter: concentration basis

| conc_basis | rows |
|---|---|
| molar | 37599 |
| mass | 17481 |
| percent_unstated_density1 | 752 |
| no_value | 390 |
| percent_wv | 332 |
| percent_w_density1 | 325 |
| unit_not_convertible | 161 |

## Default filter: scope flags (a row can carry several)

| scope_flags | rows |
|---|---|
| stereo_assumed | 8419 |
| paper_inconsistent | 7663 |
| stereo_not_stated | 3504 |
| stereo_presumed_mixture | 2338 |
| negative_ie | 1372 |
| value_from_figure | 924 |
| stereo_mixture | 741 |
| method_other | 455 |
| no_concentration | 390 |
| drug_product | 313 |
| repeats_other_paper | 273 |
| charged_smiles | 260 |
| stereo_unclear | 235 |
| conc_unit_not_convertible | 161 |
| ie_computed | 159 |
| layer_on_steel | 128 |
| polymer_name | 55 |
| expression_of_concern | 28 |

## Default filter: scope flags by block (a row can carry several)

| flag | cordata | excorr_added | excorr_v1 | mined | mined_search | All |
|---|---|---|---|---|---|---|
| charged_smiles | 0 | 0 | 2 | 258 | 0 | 260 |
| conc_unit_not_convertible | 0 | 0 | 0 | 161 | 0 | 161 |
| drug_product | 0 | 0 | 0 | 313 | 0 | 313 |
| expression_of_concern | 0 | 0 | 0 | 28 | 0 | 28 |
| ie_computed | 0 | 0 | 52 | 0 | 107 | 159 |
| layer_on_steel | 0 | 0 | 0 | 104 | 24 | 128 |
| method_other | 0 | 0 | 0 | 425 | 30 | 455 |
| negative_ie | 198 | 0 | 666 | 314 | 194 | 1372 |
| no_concentration | 0 | 0 | 58 | 289 | 43 | 390 |
| paper_inconsistent | 0 | 0 | 5 | 7602 | 56 | 7663 |
| polymer_name | 0 | 0 | 0 | 47 | 8 | 55 |
| repeats_other_paper | 11 | 1 | 10 | 251 | 0 | 273 |
| stereo_assumed | 161 | 11 | 99 | 7979 | 169 | 8419 |
| stereo_mixture | 86 | 0 | 103 | 547 | 5 | 741 |
| stereo_not_stated | 72 | 49 | 132 | 3241 | 10 | 3504 |
| stereo_presumed_mixture | 0 | 34 | 53 | 2251 | 0 | 2338 |
| stereo_unclear | 0 | 0 | 0 | 234 | 1 | 235 |
| value_from_figure | 421 | 0 | 62 | 375 | 66 | 924 |
| All | 949 | 95 | 1242 | 24419 | 713 | 27418 |

## Default filter: IE distribution

| source_block | count | mean | std | min | 25% | 50% | 75% | max |
|---|---|---|---|---|---|---|---|---|
| cordata | 2651.0 | 37.42 | 196.77 | -4834.0 | 43.72 | 69.01 | 85.68 | 99.9 |
| excorr_added | 982.0 | 78.88 | 17.65 | 3.72 | 73.0 | 84.68 | 90.78 | 99.5 |
| excorr_v1 | 4203.0 | 21.25 | 168.84 | -2949.0 | 18.0 | 57.4 | 84.2 | 100.0 |
| mined | 48319.0 | 71.72 | 26.15 | -990.1 | 60.0 | 79.0 | 90.17 | 100.0 |
| mined_search | 885.0 | 21.14 | 84.82 | -991.0 | 5.6 | 40.0 | 70.0 | 99.94 |

## Default filter: rows per year

| 5-year bin from | cordata | excorr_added | excorr_v1 | mined | mined_search | All |
|---|---|---|---|---|---|---|
| 1935 | 0 | 0 | 18 | 0 | 0 | 18 |
| 1975 | 0 | 0 | 503 | 0 | 0 | 503 |
| 1990 | 44 | 0 | 0 | 0 | 0 | 44 |
| 1995 | 116 | 0 | 175 | 68 | 0 | 359 |
| 2000 | 44 | 5 | 118 | 2777 | 0 | 2944 |
| 2005 | 358 | 54 | 416 | 7085 | 0 | 7913 |
| 2010 | 616 | 115 | 601 | 10075 | 0 | 11407 |
| 2015 | 1006 | 300 | 1744 | 16772 | 0 | 19822 |
| 2020 | 467 | 508 | 613 | 10080 | 232 | 11900 |
| 2025 | 0 | 0 | 0 | 1462 | 653 | 2115 |
| <NA> | 0 | 0 | 15 | 0 | 0 | 15 |
| All | 2651 | 982 | 4203 | 48319 | 885 | 57040 |

## Mined block: Opus outcome of the miner's values

| why | accepted | added | corrected | excluded | included | rejected | total |
|---|---|---|---|---|---|---|---|
| - | 22982 | 4220 | 23729 | 0 | 886 | 0 | 51817 |
| not a single compound (mixture) | 0 | 0 | 0 | 3812 | 0 | 0 | 3812 |
| duplicate | 0 | 0 | 2 | 0 | 0 | 3687 | 3689 |
| coating | 0 | 0 | 0 | 18 | 0 | 2605 | 2623 |
| not a single compound (polymer) | 0 | 0 | 0 | 2355 | 0 | 0 | 2355 |
| literature | 0 | 0 | 0 | 0 | 0 | 2276 | 2276 |
| mixture | 0 | 0 | 0 | 112 | 0 | 2003 | 2115 |
| not_single_compound | 0 | 0 | 0 | 0 | 0 | 1727 | 1727 |
| other | 0 | 0 | 0 | 0 | 0 | 1337 | 1337 |
| not a single compound (plant extract) | 0 | 0 | 0 | 1300 | 0 | 0 | 1300 |
| not_an_IE | 0 | 0 | 0 | 0 | 0 | 1078 | 1078 |
| not a measured value (predicted) | 0 | 0 | 0 | 1004 | 0 | 0 | 1004 |
| not a single compound (other) | 0 | 0 | 0 | 855 | 0 | 0 | 855 |
| not a measured value (literature) | 0 | 0 | 0 | 500 | 0 | 0 | 500 |
| not_corrosion | 0 | 0 | 0 | 0 | 0 | 467 | 467 |
| not a single compound (commercial) | 0 | 0 | 0 | 444 | 0 | 0 | 444 |
| not a single compound (nanomaterial) | 0 | 0 | 0 | 439 | 0 | 0 | 439 |
| no own efficiency | 0 | 0 | 0 | 349 | 0 | 0 | 349 |
| not a single compound (plant_extract) | 0 | 0 | 0 | 300 | 0 | 0 | 300 |
| predicted | 0 | 0 | 0 | 0 | 0 | 278 | 278 |
| not_in_paper | 0 | 0 | 0 | 0 | 0 | 205 | 205 |
| plant extract | 0 | 0 | 0 | 97 | 0 | 0 | 97 |
| not a single compound (mixture (plant-derived hydrolyzable tannin; the paper draws decagallolyl glucose but states it is a mixture of polygallolyl glucoses or polygallolyl quinic acid esters with 2-12 gallolyl units)) | 0 | 0 | 0 | 90 | 0 | 0 | 90 |
| not a single compound (other (commercial corrosion-inhibitor reagent; composition not disclosed)) | 0 | 0 | 0 | 55 | 0 | 0 | 55 |
| not a single compound (polymer (polyester)) | 0 | 0 | 0 | 46 | 0 | 0 | 46 |

## Mendeley rows of the checked papers

34662 rows in 3647 papers. As rated by the agents: {'wrong': 23392, 'right': 8537, 'out of scope': 2073, 'unclear': 656, 'no IE': 3, 'unchecked': 1}

Rated leniently (tools/gong_lenient.py; the rating the list of errors uses): {'wrong': 20220, 'right': 8537, 'not verified': 3172, 'out of scope': 2073, 'unclear': 656, 'no IE': 3, 'unchecked': 1}

Wrong fields, lenient rating (a row can have several):

| fields_lenient | rows |
|---|---|
| smiles | 14657 |
| not_measured | 1936 |
| medium | 1831 |
| temperature | 1654 |
| not_corrosion | 955 |
| method | 887 |
| conc | 856 |
| duration | 824 |
| ie | 811 |
| not_in_paper | 675 |
| compound | 507 |
| substrate | 364 |
| duplicate | 193 |

Material sets 4144: {'right': 3714, 'wrong': 405, 'unclear': 25}


## Stereochemistry

| status in `stereo_v2_0.csv` | flag in `scope_flags` | rows | valid | default filter |
|---|---|---|---|---|
| `none_possible` | none | 38064 | 36097 | 34655 |
| `specified` | none | 8501 | 8196 | 8073 |
| `assumed` | `stereo_assumed` | 7974 | 7820 | 7737 |
| `mixture` | `stereo_mixture` | 770 | 756 | 741 |
| `assumed_mixture` | `stereo_presumed_mixture` | 2176 | 2095 | 2095 |
| `not_stated` | `stereo_not_stated` | 3724 | 3524 | 3504 |
| `unclear` | `stereo_unclear` | 290 | 235 | 235 |
| `no_structure` | none (`no_structure` is set) | 1359 | 0 | 0 |

Rows with the flag `stereo_assumed`: 8695, of them 721 with a second stereo flag (an assumed element in a structure that stays open elsewhere).
