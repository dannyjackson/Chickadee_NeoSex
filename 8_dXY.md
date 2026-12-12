# Relative node depth across the Z chromosome

BCCH and MOCH share the most similar Z chromosomes, including in the neo non-PAR, while BCCH and CACH are most similar across the autosomes. This analysis compares the depth of BCCH–MOCH divergence on the non-recombining Z with the depth of BCCH–CACH divergence on the autosomes:

Q = RND(BCCH, MOCH; Z compartment) / RND(BCCH, CACH; autosomes)

- Q > 1: BCCH–MOCH similarity on the Z is older than BCCH–CACH similarity on the autosomes.
- Q < 1: BCCH–MOCH similarity on the Z is younger than BCCH–CACH similarity on the autosomes.

RND is dXY divided by mean dXY to the outgroup (BOCH) in the same compartment (Feder et al. 2005; Rosenzweig et al. 2016). This scaling removes differences in mutation rate between the Z and the autosomes, including male-biased mutation.

Genotypes are called at all sites, including invariant ones, because pixy needs every callable site in the dXY denominator. Only males are called: ZZ males give diploid Z genotypes. The same males are used for the autosomes.

## Setup
```
micromamba activate bcf
micromamba install -n bcf -c conda-forge -c bioconda pixy r-base

PROJDIR=/nas/bcch_for_danny
SCRIPTDIR=${PROJDIR}/scripts/Chickadee_NeoSex
mkdir -p ${PROJDIR}/analyses/dxy
```

## 8a: all-sites calls and pixy (π and dXY in 100 kb windows)
```
cd ${PROJDIR}/analyses/dxy
DO_AUTOS=0 nohup bash ${SCRIPTDIR}/8a_dxy_allsites.sh > 8a.Z.log 2>&1 &
nohup bash ${SCRIPTDIR}/8a_dxy_allsites.sh > 8a.all.log 2>&1 &
```
The first command runs the Z only. The second adds the autosomes and skips Z chunks that are already finished.

- Inputs:
  - male lists from `analyses/sex_inference/{sp}/sex_calls.tsv`
  - BAMs from `reference_lists/sorted_bams.noW_genome.txt`
  - the reference genome without the W
- Defaults:
  - 24 threads (`THREADS`)
  - 5 Mb calling chunks (`CHUNK`)
  - MAPQ and BASEQ ≥ 20
  - genotype DP ≥ 5 (`MIN_DP`)
  - site missingness ≤ 0.5 (`MAX_MISS`)
- Optional:
  - repeat mask: `NEGMASK=bed`
  - autosome subset: `AUTOS=list.txt`
- Completed chunks are skipped, so a run can be resumed.

## 8b: compartment RND, block-bootstrap CIs and Q
```
Rscript ${SCRIPTDIR}/8b_dxy_summary.R pixy --out dxy_Z \
  --auto_chroms CM059930.1,CM059931.1,CM059932.1 --auto_labels "Chr 1,Chr 2,Chr 3"
```

Z compartments are defined in BCCH reference coordinates:

| Compartment | Coordinates |
|---|---|
| neo-PAR | 0–14.78 and 25.44–62.17 Mb |
| ancestral non-PAR | 65.50–146.35 Mb |

Exclusions:
- Windows that span a compartment boundary are left out of the compartment totals.
- The neo non-PAR (63.07–65.20 Mb) and the unresolved interval beside it (65.20–65.50 Mb) are left out of the compartment totals. They are drawn in panel A.
- Windows beyond 146.35 Mb are excluded from the summaries and the figure, but they remain in `dxy_Z.windows.tsv`.
- Windows at 14.78–25.44 and 62.17–63.07 Mb are excluded from the neo-PAR totals. These intervals recombine in BCCH but not in MOCH. They are still drawn in panel A, which is shaded by recombination status in BCCH.

Panel A shows RND in every window from 0 to 146.35 Mb and marks the intervals left out of the compartment totals. Panel B summarises only the neo-PAR, the ancestral non-PAR and the autosomes.

Q is reported for the ancestral non-PAR.

Outputs:

| File | Contents |
|---|---|
| `dxy_Z.windows.tsv` | per window: dXY and RND for each ingroup pair |
| `dxy_Z.summary.tsv` | per compartment × pair: dXY, RND and Da/R, each with a 95% CI |
| `dxy_Z.test.tsv` | Q for the ancestral non-PAR, with its 95% CI |
| `dxy_Z.png`, `dxy_Z.pdf` | (A) RND along the Z; (B) RND by compartment, side by side |

Notes:
- **Confidence intervals** come from a bootstrap over 1 Mb blocks.
- **Effective population size:** the Z has a smaller ancestral Ne than the autosomes (3/4). This lowers expected Z divergence and so biases Q downward.
- **Net divergence (Da/R):** reported as a descriptive statistic and not used for Q.

## 8c: grid RND across autosomes
```
cd ${PROJDIR}/analyses/dxy
Rscript ${SCRIPTDIR}/8c_rnd_autosome_grid.R dxy_Z.windows.tsv --out rnd_autosomes
```