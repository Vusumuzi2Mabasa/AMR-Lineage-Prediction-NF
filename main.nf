nextflow.enable.dsl=2
params.outdir='results'
params.reps=30
params.rscript='Rscript'
params.windows_r=false
process ANALYSE {
 publishDir params.outdir,mode:'copy'
 input: path source
 output: path 'analysis'
 script:
 def src=params.windows_r ? "\$(wslpath -w ${source})" : "${source}"
 def dest=params.windows_r ? '\$(wslpath -w "$PWD/analysis")' : 'analysis'
 """
 "${params.rscript}" --vanilla "${src}" "${dest}" ${params.reps}
 """
}
workflow { ANALYSE(file("${projectDir}/scripts/analyse.R")) }
