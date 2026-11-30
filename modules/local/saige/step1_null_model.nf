process RUN_NULL_MODEL {
    tag "${meta.id}"
    label 'process_grm'
    container "${params.saige_container}"

    input:
         tuple val(meta), path(sparse_grm), path(sparse_grm_samples), path(plink_files), path(pheno_file), val(phenotype) 
    
    output:
        tuple val(meta), path("${prefix}.rda"), path("${prefix}.varianceRatio.txt"), emit: null_model
    
    script:
    prefix    = task.ext.prefix ?: "${meta.id}"
    def bfile = plink_files.find { f -> f.name.endsWith('.bed') }.baseName
    """
    step1_fitNULLGLMM.R     \\
        --sparseGRMFile=${sparse_grm}   \\
        --sparseGRMSampleIDFile=${sparse_grm_samples}     \\
        --plinkFile=${bfile}       \\
        --useSparseGRMtoFitNULL=TRUE    \\
        --phenoFile=${pheno_file} \\
        --phenoCol=${phenotype} \\
        --covarColList=sex \\
        --sampleIDColinphenoFile=IID \\
        --traitType=binary        \\
        --isCateVarianceRatio=TRUE      \\
        --outputPrefix=${prefix}        \\
        --IsOverwriteVarianceRatioFile=TRUE
    """
    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.rda ${prefix}.varianceRatio.txt
    """
}