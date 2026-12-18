## full scale WGS example

### ressource requirements, recommended

this pipeline requires about 5 times the input (batch) size as temporary (workdir) storage per WGS sample.

the output is normally about 1.2 times the input size (level 5 bgzip compressed fq.gz)

more than 256 GB of ram are recommended.

a WGS sample is estimated to take about 1800 cpu-hours (epyc milan).

a batch of 4 wgs samples takes about 5 days to calculate.

note: its possible to run with lower resources, but it would slow development and research.

### software setup

for now we recommend running on a single host with conda.

there are multiple ways of running the workflow. 

the simplest way is to run (portable) from a single folder, 

dependencies:

* nextflow 25.10.9
* miniforge (conda)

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

see the environment variables and nextflow-configs like `modules/oncoscanner/user.config`

#### download required reference data

```
pip install boto3
python nextflow_workflows/scripts/download_data.py reference $NGS_REFERENCE_DIR/oncoscanner_reference
```

#### generate stub data for example

```
cd nextflow_workflows
meson setup -Dreference_dir=$NGS_REFERENCE_DIR/oncoscanner_reference $MESON_BUILDDIR
meson compile -C $MESON_BUILDDIR generate-wgs
```

#### run the smoke test for example

```
meson test -C $MESON_BUILDDIR nextflow_workflow_sequence_align_interpret_smoke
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
        --samplesheet samplesheet.csv \
        --hash_db md5sum.txt \
        -c $NEXTFLOW_MODULES/oncoscanner/user.config \
        --library_type wgs \
        --input_dir $NEXTFLOW_CALLDIR \
        -profile standard \
        -offline \
        -resume \
        --tag routine_establish,wgs
```
