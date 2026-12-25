
LF_OUTPUT_DIR = join(OUTPUT_DIR, "liftover")
LF_LOG_DIR = join(LOG_DIR, "liftover")
LF_BMK_DIR = join(BENCHMARK_DIR, "liftover")


saffire_cfg = {
    "ref": {"reference": config["reference"]["path"]},
    "sm": NF_SM_ASM,
    "temp_dir": join(LF_OUTPUT_DIR, "temp"),
    "output_dir": LF_OUTPUT_DIR,
    "logs_dir": LF_LOG_DIR,
    "benchmarks_dir": LF_BMK_DIR,
    "aln_threads": config["liftover"]["threads"],
    "aln_mem": config["liftover"]["mem"],
    "mm2_opts": config["liftover"]["mm2_opts"]
}


wildcard_constraints:
    ref="reference",
    sm="|".join(NF_SM_ASM.keys()),
    ptyp="|".join(config["nucflag"]["pileup"]),


module align_asm_to_ref:
    snakefile:
        "asm-to-reference-alignment/workflow/Snakefile"
    config:
        saffire_cfg


use rule * from align_asm_to_ref as asm_ref_*


rule paf2chain:
    input:
        rules.asm_ref_bam_to_paf.output,
    output:
        join(LF_OUTPUT_DIR, "{ref}", "chain", "{sm}.chain"),
    conda:
        "../envs/tools.yaml"
    shell:
        """
        paf2chain -i {input} > {output}
        """


rule index_ref:
    input:
        ref=config["reference"]["path"],
    output:
        ref_fai=config["reference"]["path"] + ".fai",
    log:
        join(LF_LOG_DIR, "index_ref.log")
    conda:
        "../envs/tools.yaml"
    shell:
        """
        samtools faidx {input.ref}
        """


# uscs-liftover fails to liftover bedgraph for my test case for some reason despite mapping the majority of the contig.
# not worth trying to debug at this point
# need per-base liftover with itv count at any given position so can just use pyliftover even if slower
rule liftover_pileup:
    input:
        chain=rules.paf2chain.output,
        fai=rules.index_ref.output.ref_fai,
        bw=rules.nf_denovo_merge_pileup.output.bw,
    output:
        bw=join(LF_OUTPUT_DIR, "final", "{ref}_{sm}_{ptyp}.bw"),
    params:
        script=workflow.source_path("../scripts/liftover_bw.py"),
        # Also write liftover itv count at each pos
        lo_bw=lambda wc: (
            f"-lo {join(LF_OUTPUT_DIR, "final", f"{wc.ref}_{wc.sm}_{wc.ptyp}_lo.bw")}"
            if wc.ptyp == "cov"
            else ""
        )
    log:
        join(LF_LOG_DIR, "liftover_pileup_{ref}_{sm}_{ptyp}.log")
    conda:
        "../envs/tools.yaml"
    shell:
        """
        python {params.script} -i {input.bw} -c {input.chain} -f {input.fai} -o {output.bw} {params.lo_bw} 2> {log}
        """


rule liftover_all:
    input:
        expand(
            rules.asm_ref_SafFire.output.bed,
            ref="reference",
            sm=NF_SM_ASM.keys(),
        ),
        expand(rules.paf2chain.output, ref="reference", sm=NF_SM_ASM.keys()),
        expand(
            rules.liftover_pileup.output,
            ref="reference",
            sm=NF_SM_ASM.keys(),
            ptyp=config["nucflag"]["pileup"],
        ),
