"""Retrieve the perpendicular scans from the same plates for repeatability checks."""

from concurrent.futures import ThreadPoolExecutor

from analyze import read_rows
from fetch import DATA, SCANS, SNAP, Scan, fits_path, image, tap, votable


def counterparts():
    snapshot = votable((SNAP / "solution-metadata.xml").read_bytes())
    return [
        next(
            row
            for row in snapshot
            if int(row["plate_id"]) == s.plate and int(row["scan_id"]) != s.scan
        )
        for s in SCANS
    ]


def secondary():
    metadata = {int(r["solution_id"]): r for r in read_rows(DATA / "orthogonal-solutions.xml")}
    return [
        Scan(
            int(r["plate_id"]),
            int(r["scan_id"]),
            int(r["solution_id"]),
            int(metadata[int(r["solution_id"])]["process_id"]),
        )
        for r in counterparts()
    ]


def load_metadata():
    scans = ",".join(r["scan_id"] for r in counterparts())
    tap(
        DATA / "orthogonal-solutions.xml",
        f"SELECT * FROM applause_dr4.solution WHERE scan_id IN ({scans})",
    )
    tap(
        DATA / "orthogonal-scans.xml",
        f"SELECT scan_id,plate_id,filename_scan,naxis1,naxis2,file_size,"
        f"fits_checksum,fits_datasum FROM applause_dr4.scan WHERE scan_id IN ({scans})",
    )
    processes = ",".join(str(s.process) for s in secondary())
    tap(
        DATA / "orthogonal-pattern.xml",
        "SELECT solutionset_id,process_id,scan_id,plate_id,"
        f"axis,coord,shift,extrapolated FROM applause_dr4.scanner_pattern WHERE process_id IN ({processes})",
    )
    tap(
        DATA / "orthogonal-processes.xml",
        "SELECT process_id,scan_id,plate_id,pattern_ratio "
        f"FROM applause_dr4.process WHERE process_id IN ({processes})",
    )


def download(row):
    # Only plate and scan identifiers are needed to locate the frozen catalog entry.
    scan = Scan(int(row["plate_id"]), int(row["scan_id"]), int(row["solution_id"]), 0)
    image(scan)
    print(fits_path(scan).name, fits_path(scan).stat().st_size, flush=True)


if __name__ == "__main__":
    with ThreadPoolExecutor(max_workers=2) as workers:
        tasks = [workers.submit(download, row) for row in counterparts()]
        load_metadata()
        for job in tasks:
            job.result()
