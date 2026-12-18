# OncoScanner NGS pipeline

this repo contains the OncoScanner pipeline for somatic WGS and WES analysis.

the implementation is inspired by various nf-core modules and the nf-core/sarek pipeline.

## quickstart example with synthetic data

### software setup

nextflow is highly flexible.
a simplest way is to run (portably) from a single folder, 

runtime dependencies:

* nextflow 25.10.9
* miniforge (conda) with bioconda

setup dependencies:

* meson
* boto3 (python)

see docs/ for precise instructions.

then clone the pipeline:

```
git clone --recursive https://github.com/feiloo/nextflow_workflows.git
```

#### set required environment variables

```
mkdir reference nextflow_calldir nextflow_workdir nextflow_outputdir cache
export NEXTFLOW_MODULES="$(pwd)/nextflow_workflows/modules"
export NGS_REFERENCE_DIR="$(pwd)/reference"
export NEXTFLOW_CALLDIR="$(pwd)/nextflow_calldir"
export NEXTFLOW_WORKDIR_CUSTOM="$(pwd)/nextflow_workdir"
export NEXTFLOW_OUTPUTDIR_CUSTOM="$(pwd)/nextflow_outputdir"
export NEXTFLOW_STOREDIR="$(pwd)/cache"
```

### configuration

see the environment variables and nextflow-configs like `modules/oncoscanner/user.config` for default available settings

### data setup

download required reference data

```
python nextflow_workflows/scripts/download_data.py reference $NGS_REFERENCE_DIR/oncoscanner_reference
```

check reference data hashes in parallel:

```
pushd $NGS_REFERENCE_DIR/oncoscanner_reference
cat nextflow_workflows/scripts/igenomes_sha256sum.txt | parallel --pipe -N1 sha256sum -c
popd
```

#### generate stub data for example

```
pushd nextflow_workflows
meson setup -Dreference_dir=$NGS_REFERENCE_DIR/oncoscanner_reference $MESON_BUILDDIR
meson compile -C $MESON_BUILDDIR generate-wgs
cp -r $MESON_BUILDDIR/test_work $NEXTFLOW_CALLDIR/example_batch1
popd
```

### manual usage

the pipeline has multiple variations, the main variation is "align_interpret"

this version requires fastq input files with naming that matches this example:

```
X123-25_N_FFPE_1.fq.gz
X123-25_N_FFPE_2.fq.gz
X123-25_T_FFPE_1.fq.gz
X123-25_T_FFPE_2.fq.gz
```

where X123-YY is the samplename and 25 is the year.

N or T stands for normal or tumor.

FFPE or FF or BLOOD stands for formalin fixed paraffin embedded, fresh frozen, or blood source material respectively.

1 or 2 are the read direction and .fq.gz stands for bgzf/bgzip compressed fastq files.

it also requires a samplesheet.csv like this:

```
sample_id,normal_modality,tumor_modality
X123-25,FFPE,FFPE
X123-25,BLOOD,FFPE
```

lastly, a md5sum.txt that includes the hashes for the input files is required.

the pipeline uses the fastq samplesheet.csv and md5sum.txt files relative from the specified `--input_dir`.

now start the pipeline.

```
cd $NEXTFLOW_CALLDIR && nextflow \
        -log nextflow.log \
        run $NEXTFLOW_MODULES/oncoscanner/ \
        --workflow_variation align_interpret \
        --input_dir $NEXTFLOW_CALLDIR/example_batch1 \
        --samplesheet samplesheet.csv \
        --hash_db md5sum.txt \
        -c $NEXTFLOW_MODULES/oncoscanner/user.config \
        --library_type wgs \
        -profile standard \
        -offline \
        -resume \
        --tag wgs,
```

the outputs will be in $NEXTFLOW_OUTPUTDIR_CUSTOM

## AI development disclaimer

before tag 0.3.0 (18.06.2026), this repo contained no llm/agent generated code.

after this, llm/agent generated code and manipulation thereof is used, but humanly reviewed or tested.

# References, (generated, see docs/references.bib)

Paolo Di Tommaso, Maria Chatzou, Evan Floden, Pablo Prieto Barja, Emilio Palumbo, Cedric Notredame, "{Nextflow enables reproducible computational workflows}", 2017

Friederike Hanssen, Maxime U. Garcia, Lasse Folkersen, Anders Sune Pedersen, Francesco Lescai, Susanne Jodoin, Edmund Miller, Oskar Wacker, Nicholas Smith, nf-core community, Gisela Gabernet, Sven Nahnsen, "Scalable and efficient DNA sequencing analysis on different compute infrastructures aiding variant discovery", bioRxiv, 2023

Petr Danecek, James K Bonfield, Jennifer Liddle, John Marshall, Valeriu Ohan, Martin O Pollard, Andrew Whitwham, Thomas Keane, Shane A McCarthy, Robert M Davies, Heng Li, "Twelve years of SAMtools and BCFtools", GigaScience, vol. 10, no. 2, pp. giab008, 2021

Mark A. DePristo, Eric Banks, Ryan Poplin, Kiran V. Garimella, Jared R. Maguire, Christopher Hartl, Anthony A. Philippakis, Guillermo del Angel, Manuel A. Rivas, Matt Hanna, Aaron McKenna, Tim J. Fennell, Andrew M. Kernytsky, Andrey Y. Sivachenko, Kristian Cibulskis, Stacey B. Gabriel, David Altshuler, Mark J. Daly, "A framework for variation discovery and genotyping using next-generation DNA sequencing data", Nature genetics, vol. 43, no. 5, pp. 491--498, 2011

Peng Jia, Xiaofei Yang, Li Guo, Bowen Liu, Jiadong Lin, Hao Liang, Jianyong Sun, Chengsheng Zhang, Kai Ye, "MSIsensor-pro: Fast, Accurate, and Matched-normal-sample-free Detection of Microsatellite Instability", Genomics, Proteomics & Bioinformatics, vol. 18, no. 1, pp. 65-71, 2020

Shifu Chen, "fastp 1.0: An ultra-fast all-round tool for FASTQ data quality control and preprocessing", iMeta, vol. 4, no. 5, pp. e70078, 2025
