import glob
import yaml
from os.path import join, dirname, splitext


OUTPUT_DIR = config["output_dir"]
LOG_DIR = config["log_dir"]
BENCHMARK_DIR = config["benchmark_dir"]


def build_assembly_cfg() -> dict:
    shared_data = config["assemblies"]["data"]
    shared_threads = config["assemblies"]["threads"]
    shared_mem = config["assemblies"]["mem"]

    new_config = {"samples": {}}
    for name, run in config["assemblies"]["runs"].items():
        run["data"] = shared_data
        run["threads"] = shared_threads
        run["mem"] = shared_mem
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
