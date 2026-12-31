"""Multiprocessing helpers for parallelizable commands."""
from concurrent.futures import ProcessPoolExecutor


def add_jobs_argument(parser):
    """Add the standard worker-process option to a subcommand parser."""
    parser.add_argument(
        "-j", "--jobs", type=int, default=1,
        help="Number of worker processes, default 1",
    )


def run_parallel(func, items, jobs=1, initializer=None, initargs=(), chunksize=1):
    """Apply func to items in order, optionally using worker processes.

    Work runs in the current process when jobs <= 1 or only one item is given.
    Otherwise ProcessPoolExecutor.map preserves the input order of results.
    """
    items = list(items)
    if jobs is None or jobs <= 1 or len(items) <= 1:
        if initializer is not None:
            initializer(*initargs)
        return [func(item) for item in items]
    workers = min(int(jobs), len(items))
    with ProcessPoolExecutor(
        max_workers=workers,
        initializer=initializer,
        initargs=initargs,
    ) as executor:
        return list(executor.map(func, items, chunksize=chunksize))
