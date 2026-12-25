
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


rule liftover_pileup:
    input:
        chain=rules.paf2chain.output,
        fai=rules.index_ref.output.ref_fai,
        bw=rules.nf_denovo_merge_pileup.output.bw,
    output:
        bw=join(LF_OUTPUT_DIR, "final", "{ref}_{sm}_{ptyp}_lo.bw"),
        unmapped_bg=join(LF_OUTPUT_DIR, "final", "{ref}_{sm}_{ptyp}_lo_unmapped.bg.gz"),
    params:
        bg=join(LF_OUTPUT_DIR, "final", "{ref}_{sm}_{ptyp}.bg"),
        unmapped_bg=join(LF_OUTPUT_DIR, "final", "{ref}_{sm}_{ptyp}_lo_unmapped.bg"),
        lo_bg=join(LF_OUTPUT_DIR, "final", "{ref}_{sm}_{ptyp}_lo.bg"),
    log:
        join(LF_LOG_DIR, "liftover_pileup_{ref}_{sm}_{ptyp}.log")
    conda:
        "../envs/tools.yaml"
    shell:
        """
        bigwigtobedgraph {input.bw} {params.bg} &> {log}
        liftOver {params.bg} {input.chain} {params.lo_bg} {params.unmapped_bg} &>> {log}
        {{ bedgraphtobigwig {params.lo_bg} <(cut -f 1,2 {input.fai}) {output.bw} || true ;}} &>> {log}
        bgzip {params.unmapped_bg} &>> {log}
        # rm -f {params.bg} {params.lo_bg} &>> {log}
        touch {output}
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
