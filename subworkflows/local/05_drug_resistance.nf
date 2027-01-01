//
// 05 — Drug-resistance analysis, run ONCE over the pooled cohort.
//
//   BAMs ───────> 12b base counts ──┐
//   k13 BAMs ───> 12c k13 read codons ──> 13
//   bedGraphs ──> 12 amplicon coverage ──┬──> 14 frequencies ──> 15 summary plots
//                                        │
//   VCFs ───────> 13 genotype calls ─────┴──> 17 complexity of infection
//                        │
//   per_call.tsv ────────┘
//
// Every flowcell's output is pooled into a single analysis: resistance-allele
// frequencies are a property of the sample set, not of a flowcell, so splitting
// them per run would compute the wrong denominators. Per-flowcell QC is still
// emitted separately (01_qc/, 02_coverage/).
//
// The R stages key samples on (ont_multiplex_group, ont_barcode) — barcode01
// exists on every flowcell, so a barcode-only join would mis-assign samples once
// the runs are pooled.
//
// 12 -> 13 -> 14 -> 15. Stage 13 consumes stage 12's callability table: a
// specimen below the coverage threshold must be NOT CALLABLE, not wild type. They are separate processes because the stages are file-coupled —
// each reads the previous blocks off disk — so editing, say, the frequency tables
// re-runs only stage 14 under -resume.
//

include { AMPLICON_COVERAGE      } from '../../modules/local/12_amplicon_coverage'
include { PANEL_PILEUP           } from '../../modules/local/12b_panel_pileup'
include { K13_PHASING            } from '../../modules/local/12c_k13_phasing'
include { GENOTYPE_CALLS         } from '../../modules/local/13_genotype_calls'
include { RESISTANCE_FREQUENCIES } from '../../modules/local/14_resistance_frequencies'
include { SUMMARY_TABLES         } from '../../modules/local/15_summary_tables'
include { COMPLEXITY_OF_INFECTION } from '../../modules/local/17_complexity_of_infection'

workflow DRUG_RESISTANCE {
    take:
    bedgraphs     // [ bedGraph, ... ]  every run, collected
    vcfs          // [ vcf, ... ]       every run, collected
    bams          // [ meta, bam, bai ] one per barcode x amplicon
    per_calls     // [ per_call.tsv, ... ] every run, collected
    run_names     // val: list of run ids in the cohort
    resources     // path: assets/resources
    samplesheet   // path: sample metadata .xlsx

    main:
    AMPLICON_COVERAGE(bedgraphs, run_names, resources, samplesheet)

    // 13 depends on 12: a genotype cannot be called honestly without knowing
    // whether the amplicon was callable in that specimen. Without it, a
    // low-coverage specimen with no variant record is indistinguishable from a
    // wild-type one, and gets reported as wild type.
    // 12b: base counts per BAM. Stage 13 genotypes the panel markers from these,
    // so a mixed infection is called from its reads, not from a caller's record.
    PANEL_PILEUP(bams)

    // 12c: kelch13 WHO marker codons phased on single reads (kelch13 BAMs only).
    K13_PHASING(bams.filter { meta, _bam, _bai -> meta.gene == 'k13' }, resources)

    GENOTYPE_CALLS(AMPLICON_COVERAGE.out.block, vcfs, PANEL_PILEUP.out.counts.collect(),
                   K13_PHASING.out.support.mix(K13_PHASING.out.codons).collect().ifEmpty([]),   // [] when the manifest has no k13 amplicon
                   run_names, resources, samplesheet)

    RESISTANCE_FREQUENCIES(
        AMPLICON_COVERAGE.out.block,
        GENOTYPE_CALLS.out.block,
        run_names, resources, samplesheet
    )

    SUMMARY_TABLES(
        AMPLICON_COVERAGE.out.block,
        RESISTANCE_FREQUENCIES.out.block,
        run_names, resources, samplesheet
    )

    // 17 - complexity of infection, from within-sample heterozygosity. Depends on
    // the artefact catalogue emitted by stage 13: without it every specimen looks
    // polygenomic.
    COMPLEXITY_OF_INFECTION(per_calls, GENOTYPE_CALLS.out.block)

    emit:
    coverage_qc    = AMPLICON_COVERAGE.out.block
    genotype_calls = GENOTYPE_CALLS.out.block
    frequencies    = RESISTANCE_FREQUENCIES.out.block
    summary        = SUMMARY_TABLES.out.block
    complexity     = COMPLEXITY_OF_INFECTION.out.block
    versions       = PANEL_PILEUP.out.versions.first()
}
