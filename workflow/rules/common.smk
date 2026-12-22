
import sys
import glob
import yaml
from os.path import join, dirname, splitext


OUTPUT_DIR = config["output_dir"]
LOG_DIR = config["log_dir"]
BENCHMARK_DIR = config["benchmark_dir"]


def build_nucflag_sample_cfg(asm_data_cfg: dict) -> list[dict]:
    sm_cfg = []
    override_nf_cfg = config.get("nucflag", {}).get("config", {})

    for sm, cfg in asm_data_cfg["samples"].items():
        for dtype in ["hifi", "ont"]:
            try:
                reads = asm_data_cfg["samples"][sm]["data"][dtype]["path"]
            except KeyError:
                print(f"Skipping {sm} and {dtype}...", file=sys.stderr)
                continue
            sm_cfg_dtype = {
                "name": f"{sm}_{dtype}",
                "asm_fa": get_assembly(sm, asm_data_cfg),
                "reads": reads,
            }
            override_nf_cfg_dtype = override_nf_cfg.get(dtype)
            if override_nf_cfg_dtype:
                sm_cfg_dtype["config"] = override_nf_cfg_dtype
            else:
                sm_cfg_dtype["preset"] = dtype if dtype == "hifi" else "ont_r10"

            sm_cfg.append(sm_cfg_dtype)

    return sm_cfg


def build_assembly_cfg() -> dict:
    new_config = {"samples": {}}
    for name, run in config["assemblies"]["runs"].items():
        if not run.get("data"):
            run["data"] = config["assemblies"]["def_data"]

        if not run.get("threads"):
            run["threads"] = config["assemblies"]["def_threads"]
        
        if not run.get("mem"):
            run["mem"] = config["assemblies"]["def_mem"]

        new_config["samples"][name] = run

    return new_config


def get_assembly(sm, cfg):
    if sm == "reference":
        return cfg["reference"]["path"]

    assembler = cfg["samples"][sm]["assembler"]
    if assembler == "verkko":
        return expand(rules.denovo_verkko_output.output, asm=assembler, sm=sm)[0]
    else:
        return expand(rules.denovo_hifiasm_output.output, asm=assembler, sm=sm)[0]


ASM_DATA_CFG = build_assembly_cfg()
