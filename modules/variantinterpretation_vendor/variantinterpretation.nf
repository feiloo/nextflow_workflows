// tagroi includes
include { PREPAREBEDFILE                            } from './preparebedfile'
// include { TABIX_BGZIP as FIRST_COMPRESS             } from './nf-core/tabix/bgzip/main'
include { TABIX_BGZIP as SECOND_COMPRESS            } from './nf-core/tabix/bgzip/main'
include { TABIX_TABIX                               } from './nf-core/tabix/tabix/main'
include { BCFTOOLS_INDEX 			    } from './nf-core/bcftools/index/main'
include { BCFTOOLS_INDEX as TAGROI_INDEX            } from './nf-core/bcftools/index/main'
// include { BCFTOOLS_ANNOTATE as BCFTOOLS_ADDROI      } from './nf-core/bcftools/annotate/main'
// include { BCFTOOLS_ANNOTATE as BCFTOOLS_RMVROI      } from './nf-core/bcftools/annotate/main'
// include { VEMBRANE_TAG as FILTER_TAGROI             } from './vembrane/tag/main'


// variantinterpretation includes
include { CHECKBEDFILE                              } from './checkbedfile'
include { SAMTOOLS_DICT                             } from './nf-core/samtools/dict/main'
include { SAMTOOLS_FAIDX                            } from './nf-core/samtools/faidx/main'
include { VCFPROC                                   } from './process_vcf'
include { ENSEMBLVEP_VEP                            } from './nf-core/ensemblvep/vep/main'
include { TMB_CALCULATE                             } from './tmbcalculation'
include { UKB_TOOL                                  } from './UKB_tool'
include { UKB_TOOL_ONCOKB                           } from './UKB_tool'

// tsv_conversion includes
include { VEMBRANE_CREATE_FIELDS } from './vembrane/create-vembrane-fields/main'
include { VEMBRANE_VEMBRANETABLE } from './vembrane/table/main'


/*
process TABIX_BGZIP {
    tag "$meta.id"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/htslib:1.20--h5efdd21_2' :
        'biocontainers/htslib:1.20--h5efdd21_2' }"

    input:
    tuple val(meta), path(input)

    output:
    tuple val(meta), path("${output}")    , emit: output
    tuple val(meta), path("${output}.gzi"), emit: gzi, optional: true
    path  "versions.yml"                  , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix   = task.ext.prefix ?: "${meta.id}"
    in_bgzip = ["gz", "bgz", "bgzf"].contains(input.getExtension())
    extension = in_bgzip ? input.getBaseName().tokenize(".")[-1] : input.getExtension()
    output   = in_bgzip ? "${prefix}.${extension}" : "${prefix}.${extension}.gz"
    command = in_bgzip ? '-d' : ''
    // Name the index according to $prefix, unless a name has been requested
    if ((args.matches("(^| )-i\\b") || args.matches("(^| )--index(\$| )")) && !args.matches("(^| )-I\\b") && !args.matches("(^| )--index-name\\b")) {
        args = args + " -I ${output}.gzi"
    }
    """
    bgzip $command -c $args -@${task.cpus} $input > ${output}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        tabix: \$(echo \$(tabix -h 2>&1) | sed 's/^.*Version: //; s/ .*\$//')
    END_VERSIONS
    """

    stub:
    prefix   = task.ext.prefix ?: "${meta.id}"
    in_bgzip = ["gz", "bgz", "bgzf"].contains(input.getExtension())
    output   = in_bgzip ? input.getBaseName() : "${prefix}.${input.getExtension()}.gz"

    """
    echo "" | gzip > ${output}
    touch ${output}.gzi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        tabix: \$(echo \$(tabix -h 2>&1) | sed 's/^.*Version: //; s/ .*\$//')
    END_VERSIONS
    """
}
*/


process BCFTOOLS_ADDROI {
    label 'process_low'

    conda "bioconda::bcftools=1.20"

    input:
    tuple val(meta), path(input)
    path(annotations)
    // path(annotations_index)
    path(header_lines)

    output:
    tuple val(meta), path("*.{vcf,vcf.gz,bcf,bcf.gz}"), emit: vcf
    tuple val(meta), path("*.tbi")                    , emit: tbi, optional: true
    tuple val(meta), path("*.csi")                    , emit: csi, optional: true

    when:
    task.ext.when == null || task.ext.when

    script:
    // Annotate regions contained in the provided BED-file using INFO/ROI='TRUE'
    def prefix  = task.ext.prefix ?: "${meta.id}"
    def header_file = header_lines ? "--header-lines ${header_lines}" : ''
    def annotations_file = annotations ? "--annotations ${annotations}" : ''

    def extension = "vcf"

    if ("$input" == "${prefix}.${extension}") error "Input and output names are the same, set prefix in module configuration to disambiguate!"
    """

    bcftools \\
        annotate \\
        --columns CHROM,FROM,TO,ROI \\
        $annotations_file \\
        $header_file \\
        --output ${prefix}.${extension} \\
        --threads $task.cpus \\
        $input
    """
}

process FILTER_TAGROI {
    tag "$meta.id"
    label 'process_low'

    conda "bioconda::vembrane=1.0.7"

    input:
    tuple val(meta), path(vcf)
    val tagargs

    output:
    tuple val(meta), path("*.vcf"), emit: vcf

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"

    """
    vembrane tag \\
        --output ${prefix}_tag.vcf \\
        --output-fmt vcf \\
        $tagargs \\
        $args \\
        $vcf

    """
}

process BCFTOOLS_RMVROI {
    label 'process_low'

    conda "bioconda::bcftools=1.20"

    input:
    tuple val(meta), path(input)
    path(annotations)
    path(annotations_index)
    path(header_lines)

    output:
    tuple val(meta), path("*.{vcf,vcf.gz,bcf,bcf.gz}"), emit: vcf
    tuple val(meta), path("*.tbi")                    , emit: tbi, optional: true
    tuple val(meta), path("*.csi")                    , emit: csi, optional: true

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix  = task.ext.prefix ?: "${meta.id}"
    def header_file = header_lines ? "--header-lines ${header_lines}" : ''
    def annotations_file = annotations ? "--annotations ${annotations}" : ''
    def extension = "vcf.gz"

    if ("$input" == "${prefix}.${extension}") error "Input and output names are the same, set prefix in module configuration to disambiguate!"

    // Remove INFO/ROI=TRUE to keep INFO-Tag number consistent

    """

    bcftools \\
        annotate \\
	--output-type z \\
	-x INFO/ROI \\
        $annotations_file \\
        $header_file \\
        --output ${prefix}.${extension} \\
        --threads $task.cpus \\
        $input

    """
}

workflow TAGROI {

    take:
    bedfile             // path to BED file
    vcf_tbi             // channel: [ val(meta), path(vcf), path(tbi) ]

    main:

    // create a temprorary file with header lines for bcftools annotate
    def tmpdir = "/tmp/cio_variantinterpretation_header_lines_${workflow.sessionId}.txt"
    def f = file("${tmpdir}")
    f.text = "##INFO=<ID=ROI,Number=1,Type=String,Description=\"Region is present in the target regions BED file specified in variantinterpretation pipeline\">"
    annotation_header = Channel.value("${tmpdir}")


    // a lot of the rewriting/refactoring here is because of code-bloat
    // but additionally, this removes the repeated compression and decompression
    // which doesnt significantly increase disk usage, since the wgs fastq data is hugely bigger

    // Include a boolean flag in the provided BED file for bcftools annotate
    PREPAREBEDFILE (
        bedfile
    )
    ch_tagbedfile = PREPAREBEDFILE.out.tagged_bedfile.map{it -> [ [ id:it.baseName ], it ] }

    // Compress with BGZIP and index with tabix
    /*
    FIRST_COMPRESS ( ch_tagbedfile )

    ch_posttabix = FIRST_COMPRESS.out.output.map{ in -> in[1] }.collect() // isolate filepath

    TABIX_TABIX ( FIRST_COMPRESS.out.output )

    ch_posttabix_idx = TABIX_TABIX.out.tbi.map{ in -> in[1] }.collect() // isolate filepath
    */

    BCFTOOLS_ADDROI (
        vcf_tbi.map{ k -> [k[0], k[1]] }, 
        ch_tagbedfile.map{ k,v -> v },
        annotation_header
    )

    // Tag FILTER field in VCF
    ch_tagarg = channel.value('--tag not_in_ROI="INFO[\'ROI\'] == \'TRUE\'"')

    FILTER_TAGROI (
        BCFTOOLS_ADDROI.out.vcf,
        ch_tagarg
    )

    // Re-Compress and Index VCF after vembrane decompression

/*
    SECOND_COMPRESS(
        FILTER_TAGROI.out.vcf
    )

    TAGROI_INDEX(
        SECOND_COMPRESS.out.output
    )
    ch_removeroi = SECOND_COMPRESS.out.output.join(TAGROI_INDEX.out.tbi)
    */

    ch_removeroi = FILTER_TAGROI.out.vcf

    // Generate index for mixing with output data for downstream processes

    BCFTOOLS_RMVROI (
        ch_removeroi, [], [], []
    )

    BCFTOOLS_INDEX  (
        BCFTOOLS_RMVROI.out.vcf
    )
    ch_posttagging = BCFTOOLS_RMVROI.out.vcf.join(BCFTOOLS_INDEX.out.tbi)

    emit:
    vcf_tbi     =   ch_posttagging
}

workflow VARIANTINTERPRETATION {

    take:
    ch_samplesheet
    ch_fasta
    ch_vep_cache
    ch_vep_cache_version
    ch_vep_genome
    ch_vep_species
    ch_vep_extra_files
    ch_annotation_fields
    ch_bedfile
    ch_custom_filters
    ch_library_type
    use_proprietary_arg

    main:

    // yikes, nextflow type coerces the argument values (true and false, ...) into boolean instead of keeping them strings
    if (use_proprietary_arg == null) {
      use_proprietary = false
    } else if (use_proprietary_arg == true) {
      use_proprietary = true
    } else if (use_proprietary_arg == false) {
      use_proprietary = false
    } else {
      throw new IllegalArgumentException("use_proprietary must be boolean: true or false")
    }

    if (use_proprietary){
              println 'enabeling proprietary features'
    }

    if (!params.tsv && params.report) error("ERROR: Needs to create TSV file for generating HTML report.")
    if (!params.tsv && params.calculate_tmb) error("ERROR: Need to create TSV file for calculating TMB.")
    if (!params.bedfile && params.tag_roi) error("ERROR: Need to specify bedfile for region-of-interest tagging.")
    if (!params.bedfile && params.calculate_tmb) error("ERROR: Need to specify bedfile for calculating TMB.")
    if (!params.read_depth && params.calculate_tmb) error("ERROR: Need to specify the read_depth FORMAT field for calculating TMB.")

    // create tbi index for vcf
    BCFTOOLS_INDEX ( ch_samplesheet )
    vcf_tbi = ch_samplesheet.join(BCFTOOLS_INDEX.out.tbi)

    // create sequence dictionary and faidx index of reference FASTA
    fasta_ref = ch_fasta.map { ch_fasta -> ['ref', ch_fasta] }
    SAMTOOLS_DICT( fasta_ref )
    SAMTOOLS_FAIDX( fasta_ref, [[], []] )

    CHECKBEDFILE ( ch_bedfile )

    // ROI-tagging of VCF entries
    tagroi_vcf = TAGROI (ch_bedfile, vcf_tbi).vcf_tbi

    // VCF filtering and normalization
    VCFPROC (tagroi_vcf, ch_fasta)
    // TODO: deleted vcf merging, might readd later but then cleaner
    proc_vcf=VCFPROC.out.vcf.map { meta, vcf -> tuple( meta, vcf, []) }

    ENSEMBLVEP_VEP( proc_vcf,
                    ch_vep_genome,
                    ch_vep_species,
                    ch_vep_cache_version,
                    ch_vep_cache,
                    fasta_ref,
                    ch_vep_extra_files)
    ch_vcf_tf = ENSEMBLVEP_VEP.out.vcf

    // Use custom filters to tag variants and create subsets
    if (params.custom_filters) {
        PRESETS_FILTER_REPORT ( ch_vcf_tf,
                                ch_custom_filters)
        ch_vcf_tag = PRESETS_FILTER_REPORT.out.vcf
    } else {
        ch_vcf_tag = ch_vcf_tf
    }


    // MODULE: TSV conversion with vembrane table

    VEMBRANE_CREATE_FIELDS (ch_vcf_tag, ch_annotation_fields)
    VEMBRANE_VEMBRANETABLE (ch_vcf_tag, VEMBRANE_CREATE_FIELDS.out.fields, VEMBRANE_CREATE_FIELDS.out.header )
    ch_tsv      =   VEMBRANE_VEMBRANETABLE.out.tsv

    // MODULE: TMB calculation
    /*
    somatic_files = TSV_CONVERSION.out.tsv.filter { meta, file ->
                         !meta.id.contains('_Tpavegermline')
                    }

    TMB_CALCULATE ( somatic_files,
                    ch_bedfile
                )
    */

    // MODULE: UKB filter and annotation

    ukb_results = Channel.empty()
    use_oncokb_token = use_proprietary

    println "using new ukb_tool"
    if( use_oncokb_token == true ){
        println 'using onkokb token'
        filtout = UKB_TOOL_ONCOKB(ch_tsv, ch_library_type)
    }
    else {
        filtout = UKB_TOOL(ch_tsv, ch_library_type)
        }
    tmb = filtout.tmb.map{it -> it[1]}
    annotated_variants = filtout.annotated_variants
    ukb_results = ukb_results.mix(annotated_variants.map{ it -> it[1]} ).mix(tmb)

    emit:
    ukb_results

}
