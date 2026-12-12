"""Stage guide outputs on their destination filesystems and publish them together."""
from contextlib import contextmanager, ExitStack, suppress
import csv
import os
from pathlib import Path
import tempfile

MEX = ("features.txt", "barcodes.txt", "matrix.mtx")


def validate_paths(inputs, outputs, mex):
    seen = set()
    identities = set()
    for is_output, paths in [(False, inputs), (True, outputs)]:
        for path in paths:
            if path is None:
                continue
            real = path.resolve()
            identity = None
            if path.exists():
                stat = path.stat()
                identity = (stat.st_dev, stat.st_ino)
            if is_output:
                if real in seen or identity in identities:
                    raise ValueError(f"guide output aliases another file: {path}")
                if path.is_symlink() or (path.exists() and not path.is_file()):
                    raise ValueError(f"expected a regular output file: {path}")
                if path.parent != mex and not path.parent.is_dir():
                    raise ValueError(f"missing output directory: {path.parent}")
            seen.add(real)
            if identity is not None:
                identities.add(identity)
    if mex and any(path.resolve() in mex.resolve().parents or path.resolve() == mex.resolve()
                   for path in outputs):
        raise ValueError(f"guide output conflicts with MEX directory: {mex}")


def publish(staged):
    # Keep originals alongside the staged files until every rename succeeds.
    backups = {}
    for dest, temp in staged.items():
        if not temp.is_file():
            raise OSError(f"missing staged guide output: {dest}")
        if dest.exists():
            backup = temp.with_suffix(".previous")
            os.link(dest, backup)
            backups[dest] = backup
    replaced = []
    try:
        for dest, temp in staged.items():
            os.replace(temp, dest)
            replaced.append(dest)
    except OSError:
        for dest in reversed(replaced):
            if dest in backups:
                os.replace(backups[dest], dest)
            else:
                dest.unlink()
        raise


@contextmanager
def guide_outputs(inputs, output, mex, metrics=None):
    paths = [mex / name for name in MEX] if mex else []
    if metrics:
        paths.append(metrics)
    paths.append(output)
    validate_paths(inputs, paths, mex)
    with ExitStack() as stack:
        if mex and not mex.exists():
            mex.mkdir(parents=True)

            def remove_empty_mex():
                # Preserve the original failure and any files another writer added.
                with suppress(OSError):
                    mex.rmdir()

            stack.callback(remove_empty_mex)

        def stage(parent):
            return Path(stack.enter_context(tempfile.TemporaryDirectory(dir=parent)))

        tmp = stage(output.parent)
        matrix = stage(mex) if mex else None
        report = stage(metrics.parent) / "metrics.tsv" if metrics else None
        table = tmp / "counts.tsv"
        staged = {mex / name: matrix / name for name in MEX} if mex else {}
        if metrics:
            staged[metrics] = report
        staged[output] = table
        yield tmp, table, matrix, report
        publish(staged)


def write_mex(table, guides, cells, column, directory):
    """Write one count column as features.txt, barcodes.txt and matrix.mtx (guides by barcodes)."""
    with table.open(newline="") as handle:
        pairs = [(row["barcode"], row["guide"], int(row[column])) for row in csv.DictReader(handle, delimiter="\t")]
    barcodes = cells if cells is not None else sorted({barcode for barcode, _, _ in pairs})
    col = {barcode: j for j, barcode in enumerate(barcodes, 1)}
    row = {guide: i for i, guide in enumerate(guides, 1)}
    entries = sorted((col[barcode], row[guide], n) for barcode, guide, n in pairs if n)
    (directory / "features.txt").write_text("".join(guide + "\n" for guide in guides))
    (directory / "barcodes.txt").write_text("".join(barcode + "\n" for barcode in barcodes))
    with (directory / "matrix.mtx").open("w") as out:
        out.write("%%MatrixMarket matrix coordinate integer general\n")
        out.write(f"{len(guides)} {len(barcodes)} {len(entries)}\n")
        out.writelines(f"{i} {j} {n}\n" for j, i, n in entries)
