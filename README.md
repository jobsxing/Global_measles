# Code for “Virus genomics and pandemic perturbations reveal the global lineage dynamics underlying measles transmission and resurgence”

This repository collects major analysis code, figure inputs, and BEAST XML configurations supporting the manuscript.

## Repository contents

| Directory | Scientific purpose 
| --- | --- 
| `meta-epi/` | Epi and meta-analaysis data
| `epoch-DTA/` | Summarize DTA migration networks and net export across four periods, together with epoch-structured GLM predictor effects and two vaccination-dose sensitivity analyses.
| `N450_WGS-sensitivity/` | Compare matched N450 and WGS analyses, root-age-calibrated N450 analyses, and the main N450 dataset using temporal source/sink summaries and tanglegrams. 
| `continuous_phylo/` | Quantify continuous diffusion velocity and diffusion coefficient, and their temporal relationship with global measles incidence.
| `Euro_resurge/` | Quantify introductions into WHO EURO from the global pool under the primary two-state design (538 Europe : 1,469 global non-EUR) and the primary four-state elimination-status design.
| `USA_resurge/` | Quantify introductions into the USA by using N450 and WGS, interstate migration using WGS, and associations with case counts.
| `phylo_metapopu/` | Quantify region-year metapopulation connections and regional transition Markov-jump histories.

## Data availability and third-party restrictions

### Air passenger volumes (OAG)

International and within-region air passenger volumes were obtained under a commercial licence from OAG Aviation Worldwide Ltd. Redistribution of OAG data is not permitted under the terms of that licence. Accordingly, the three air-traffic predictors used by the epoch-structured GLM — `inter_air_amount`, `intra_air_amount_origin` and `intra_air_amount_destination`, each specified for four epochs — have been redacted from the deposited BEAST XML files:

- `epoch-DTA/xml/combined_GLM_primary/phylogeo.merge_vaccineindex_1.xml`
- `epoch-DTA/xml/combined_GLM_MCV1only/phylogeo.merge_MCV1only_1.xml`
- `epoch-DTA/xml/combined_GLM_MCV2only/phylogeo.merge_MCV2only_1.xml`

In each file the twelve affected `<parameter>` elements retain their identifiers and their position within the design matrix, but their values are replaced by the placeholder `OAG_LICENSED_DATA_REDACTED`. Each redacted element is preceded by an XML comment recording the dimension and transformation of the omitted vector. The files will therefore not execute as deposited; substituting the corresponding values restores them to the exact configurations used in the analyses reported in the manuscript.

Each omitted vector comprises 156 entries corresponding to the 13 demes and their 12 ordered destination pairs, aggregated from country-level annual passenger volumes to the deme level, averaged within each epoch, log-transformed, and standardized to zero mean and unit variance. These vectors are therefore dimensionless relative quantities from which the underlying passenger volumes cannot be recovered. Investigators holding an OAG licence can regenerate them from an equivalent extract following the procedure described in the Methods and Supplementary Note 1.

All remaining model specifications in these files are complete and unaltered, including the tree and substitution models, the epoch structure, the BSSVS and GLM parameterization, the operator and prior blocks, and the 39 non-OAG predictor vectors. All other BEAST XML files in this repository are deposited in full. Covariates derived from UNHCR, World Bank and World Health Organization sources are public and are included without restriction.

OAG data may be licensed from OAG Aviation Worldwide Ltd (https://www.oag.com).
