# Easy MSMC2

These are scripts to make your life easier if you're running [MSMC2](https://github.com/stschiff/msmc2) on your computer/cluster.

It goes from a single diploid genome, going straight from **reads + reference genome** to MSMC2 output. After you finish running MSMC2, you can use [MSMC2 Pretty Plot](https://github.com/aersoares81/MSMC2-Pretty-Plot) to plot your results.

> [!WARNING]  
> This was designed to be used with systems running SLURM. Also, there are some hard-coded things, like a limit of 36 threads, because that's how big the nodes are in our cluster. If you have a bigger machine, dig into the script and edit it accordingly.

There are two versions, depending on the sequencing data:

| Script | Reads | Mapping | Mappability mask |
|---|---|---|---|
| `scripts/msmc2_illumina.sh` | Illumina paired-end | `minimap2 -x sr` | on (GenMap, k=35) |
| `scripts/msmc2_hifi.sh` | PacBio HiFi | `minimap2 -x map-hifi` | off by default (optional, k=150) |

## Step-by-step inside each version of the script

1. Indexes the reference and selects scaffolds longer than `MIN_SCAF_LEN` (default 10 Mb).
2. Maps the reads with minimap2 and sorts and indexes the BAM.
3. For each scaffold, computes mean coverage and calls SNPs with `bcftools mpileup | bcftools call -c`.
   `bamCaller.py` then builds a callability mask that keeps sites with 0.5x to 2x the mean coverage.
4. Optionally builds a mappability mask with GenMap.
5. Builds MSMC2 input files with `generate_multihetsep.py`.
6. Runs `msmc2` on all scaffolds together.

If a run stops, finished steps (mapping, each scaffold's calls) are skipped when you run it again.
To redo a step, delete its output.

## Installation

```bash
git clone https://github.com/<user>/msmc2-pipeline.git
cd msmc2-pipeline
```

### Option A: conda

```bash
conda env create -f environment.yml      # creates an env called "msmc2"
conda activate msmc2
bash scripts/install_msmc_tools.sh
```

### Option B: pixi

```bash
pixi install                             # creates the env in .pixi/
pixi run install-msmc-tools
```

(on older pixi versions, rename `[workspace]` to `[project]` in `pixi.toml`.)

### msmc-tools

`bamCaller.py` and `generate_multihetsep.py` come from
[msmc-tools](https://github.com/stschiff/msmc-tools), which is not on conda.
The install script clones it into `tools/msmc-tools`. Point the pipeline scripts to it with
`MSMC_TOOLS_DIR=/full/path/to/msmc2-pipeline/tools/msmc-tools`.

## Usage

1. Copy the script you need and edit the `CONFIG` block at the top:
   `SAMPLE`, `REFERENCE`, the read files, `OUTDIR` and `MSMC_TOOLS_DIR`.
   Also adjust the `#SBATCH` lines for your cluster.
2. Activate the environment. Either:
   - activate it before submitting (`conda activate msmc2`, then `sbatch` passes it on), or
   - uncomment the conda or pixi activation line in the script.
3. Check that all tools are found (this takes a few seconds, so you can run it on a login node):
   ```bash
   CHECK_ONLY=1 bash scripts/msmc2_hifi.sh
   ```
4. Submit:
   ```bash
   sbatch scripts/msmc2_hifi.sh
   ```

The scripts put the active environment first on `PATH`, so older copies of tools elsewhere
(for example in `~/bin` or `~/.pixi/bin`) are not used by mistake.

## Outputs

```
OUTDIR/
├── scaffolds_min10000000.txt       scaffolds analysed
├── mean_coverage.txt               mean coverage per scaffold
├── bam/                            sorted BAM + CSI index
├── calls/                          per-scaffold VCFs and coverage masks
├── mappability/                    GenMap mask (if used)
├── msmc2_input/                    multihetsep files
└── msmc2_output/
    └── SAMPLE_<tag>.final.txt      MSMC2 result
```

`<tag>` is `nomask` or `map_k<K>`. Runs with and without the mappability mask therefore keep
separate files and can be compared directly.

## Notes

**Mappability mask.** The mask removes regions where reads of a given length cannot be placed
uniquely. Reads mapped to the wrong copy of a repeat create false heterozygous sites, which
inflate recent Ne. k=35 is the standard for short reads. HiFi reads (15–20 kb) span most
repeats and map uniquely through them, so a k=35 mask would discard much usable sequence.
For HiFi, the MAPQ filter and the coverage mask (which catches collapsed repeats) usually
suffice. Running once with and once without the mask (`USE_MAPPABILITY_MASK=true`, `K=150`)
is a simple robustness check.

> [!WARNING]  
> I recommend running with and without Mappability Mask and check your results. I am still investigating if it's really 100% ok to turn the masking step off for HiFi reads.

**Coverage.** `bamCaller.py` keeps sites between half and twice the mean coverage. With low
coverage (below about 15x) many heterozygous sites are missed, which biases Ne downwards.

**Scaling results.** MSMC2 output is in scaled units. With mutation rate `mu` (per site per
generation) and generation time `g` (years):

- time (years) = `left_time_boundary / mu * g`
- Ne = `(1 / lambda) / (2 * mu)`

**Large scaffolds.** The BAM is indexed with CSI (`samtools index -c`), which works for
scaffolds longer than 512 Mb.

## Requirements

minimap2 ≥ 2.24, samtools ≥ 1.10, bcftools ≥ 1.10 (≥ 1.13 for HiFi), htslib, bedtools,
GenMap, MSMC2 ≥ 2.1, Python 3, msmc-tools. All except msmc-tools are installed by the
conda or pixi environment.

## References

- Schiffels S, Wang K (2020). MSMC and MSMC2: the Multiple Sequentially Markovian Coalescent.
  *Methods Mol Biol* 2090:147–166.
- Li H (2018). Minimap2: pairwise alignment for nucleotide sequences. *Bioinformatics* 34:3094–3100.
- Danecek P et al. (2021). Twelve years of SAMtools and BCFtools. *GigaScience* 10:giab008.
- Pockrandt C et al. (2020). GenMap: ultra-fast computation of genome mappability.
  *Bioinformatics* 36:3687–3692.
