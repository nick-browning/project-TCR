include { PYSRADB } from './Modules/pysradb.nf'

workflow {
    PYSRADB(Channel.of(params.gse))
}