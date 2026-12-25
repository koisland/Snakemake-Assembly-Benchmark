# Snakemake-Assembly-Benchmark
Assembly benchmarking tool.

> WIP

## Goals
* Learn pbzarr API
* Replicate homopolymer analysis maybes
* View single plot with misassemblies across ref coordinates
    * If deletion in qry relative to ref, dotted line down
    * If duplication in qry relative to ref, squiggle line up

```bash
snakemake -p --configfile config/config.yaml -c 2 -n
```
