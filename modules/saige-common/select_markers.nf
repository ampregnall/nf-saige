process SELECT_GRM_MARKERS {
    tag "${meta.id}"
    label 'process_plink'
    container "quay.io/biocontainers/plink2:2.0.0a7.post13--hea6131b_0"

    input:
        tuple val(meta), path(prune_ins), path(acounts)
    
    output:
         tuple val(meta), path("extract.txt"), emit: markers

    script:
    """
    awk 'FNR==1 && NR!=1 {next} {print}' *.acount > combined.acount
    cat ${prune_ins} > all.prune.in
    
    awk 'NR==1{for(i=1;i<=NF;i++){if(\$i=="ID")id=i; if(\$i=="ALT_CTS")ac=i; if(\$i=="OBS_CT")ob=i}; next}
         {
         mac=\$ac; if(\$ob-\$ac<mac) mac=\$ob-\$ac;
         if(mac>=10 && mac<=20) print \$id > "mac10_20.txt";
         else if(mac>20)        print \$id > "mac20plus.txt"
         }' "combined.acount"
    
    shuf -n "${params.grm_n_rare_markers}" --random-source=<(yes) "mac10_20.txt"  > "rare_sel.txt" || true
    grep -vxFf "all.prune.in" "mac20plus.txt" | shuf -n "${params.grm_n_rare_markers}" --random-source=<(yes) >> "rare_sel.txt" || true
    cat "all.prune.in" "rare_sel.txt" | sort -u > "extract.txt"
    """
    stub:
    """
    touch extract.txt
    """
}