import sys
import argparse
import pybigtools
import polars as pl
import pyliftover as lo
from concurrent.futures import ProcessPoolExecutor, Future


Interval = tuple[str, int, int, float]


def liftover_pbcoord(chain: str, bw: str, chrom: str, size: int, *, store_lo_itvs: bool) -> tuple[list[Interval], list[Interval] | None]:
    lo_chain = lo.LiftOver(chain)
    bw: pybigtools.BBIReader = pybigtools.open(bw)

    # Original value
    oitvs: list[Interval] = []
    # Number of lifted over intervals at position
    lo_itvs: list[Interval] = []

    if store_lo_itvs:
        def write_lo_itv(pos: int, lo_coords: list):
            lo_itvs.append((chrom, pos, pos+1, float(len(lo_coords))))
    else:
        def write_lo_itv(pos: int, lo_coords: list):
            pass

    print(chrom, file=sys.stderr)
    for pos in range(0, size):
        lo_coords = lo_chain.convert_coordinate(chrom, pos)

        write_lo_itv(pos, lo_coords)
        
        if not lo_coords or len(lo_coords) > 1:
            continue

        lo_chrom, lo_pos, *_ = lo_coords[0]

        try:
            _, _, value = next(bw.records(chrom=lo_chrom, start=lo_pos, end=lo_pos+1))
        except StopIteration:
            continue

        oitvs.append((chrom, pos, pos+1, value))
    return oitvs, lo_itvs if lo_itvs else None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("-i", "--infile", help="Input bigwig.")
    ap.add_argument("-o", "--outfile", default="out.bw", help="Output bigwig in target coordinates.")
    ap.add_argument("-lo", "--lo_outfile", default=None, help="Output bigwig in target coordinates with number of intervals at position.")
    ap.add_argument("-c", "--chain", help="Input chain file.")
    ap.add_argument("-f", "--fai", help="Input fai for chroms.")

    args = ap.parse_args()

    bw: pybigtools.BBIReader = pybigtools.open(args.infile, "r")
    obw: pybigtools.BBIReader = pybigtools.open(args.outfile, "w")
    olobw: pybigtools.BBIReader | None = None
    if args.lo_outfile:
        olobw = pybigtools.open(args.lo_outfile, "w")

    fai = pl.read_csv(
        args.fai,
        separator="\t",
        new_columns=["chrom", "size"],
        columns=[0, 1],
        has_header=False
    )
    chroms: dict[str, int] = dict(fai.iter_rows())

    futures: list[Future[tuple[list[Interval], list[Interval]]]] = []
    with ProcessPoolExecutor() as pool:
        for chrom, size in fai.iter_rows():
            future = pool.submit(
                liftover_pbcoord,
                args.chain, args.infile, chrom, size,
                store_lo_itvs=olobw is not None
            )
            futures.append(future)
    
    for future in futures:
        if future.cancelled():
            print(f"Failed for reason: {future.exception()}", file=sys.stderr)
            continue

        if future.done():
            oitvs, lo_itvs = future.result()
            obw.write(chroms=chroms, vals=oitvs)
            if olobw:
                olobw.write(chroms=chroms, vals=lo_itvs)


if __name__ == "__main__":
    raise SystemExit(main())
