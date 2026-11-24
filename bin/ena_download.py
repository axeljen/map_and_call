#!/usr/bin/env python3

import hashlib
import http.client
import json
from pathlib import Path
import re
import sys
import tempfile
from urllib.error import URLError
from urllib.parse import urlencode, urlsplit
from urllib.request import urlopen


class ENADownloadError(Exception):
    pass


def paired_files(accession):
    query = urlencode({
        "accession": accession,
        "result": "read_run",
        "fields": "run_accession,fastq_ftp,fastq_md5,fastq_bytes",
        "format": "json",
    })
    with urlopen("https://www.ebi.ac.uk/ena/portal/api/filereport?" + query, timeout=60) as response:
        records = json.load(response)
    if not isinstance(records, list) or len(records) != 1:
        raise ENADownloadError("ENA did not return exactly one run")
    record = records[0]
    if not isinstance(record, dict) or record.get("run_accession") != accession:
        raise ENADownloadError("ENA returned an unexpected run")
    fields = [record.get(key) for key in ("fastq_ftp", "fastq_md5", "fastq_bytes")]
    if not all(isinstance(value, str) and value for value in fields):
        raise ENADownloadError("ENA FASTQ URLs, checksums or sizes are unavailable")
    urls, checksums, sizes = [value.split(";") for value in fields]
    if not len(urls) == len(checksums) == len(sizes) == 2:
        raise ENADownloadError("ENA does not provide exactly two paired FASTQs")
    files = {}
    for url, checksum, size in zip(urls, checksums, sizes):
        parsed = urlsplit(url if "://" in url else "https://" + url)
        if (parsed.scheme not in ("ftp", "https")
                or parsed.netloc not in ("ftp.sra.ebi.ac.uk", "ftp.ebi.ac.uk")
                or not parsed.path.startswith("/vol1/")
                or parsed.query or parsed.fragment):
            raise ENADownloadError("ENA returned an unsupported FASTQ URL")
        name = Path(parsed.path).name
        if name not in (f"{accession}_1.fastq.gz", f"{accession}_2.fastq.gz") or name in files:
            raise ENADownloadError("ENA returned an unsupported paired FASTQ layout")
        if not re.fullmatch(r"[0-9a-fA-F]{32}", checksum) or not size.isdigit() or int(size) <= 0:
            raise ENADownloadError("ENA returned an invalid checksum or file size")
        files[name] = ("https://" + parsed.netloc + parsed.path, checksum.lower(), int(size))
    return files


def download(accession, output_dir):
    files = paired_files(accession)
    # Stage on shared storage, not CPU-proportional local scratch.
    with tempfile.TemporaryDirectory(prefix="ena-download.", dir=output_dir) as temporary:
        for name, (url, checksum, expected_size) in files.items():
            digest = hashlib.md5()
            size = 0
            target = Path(temporary) / name
            with urlopen(url, timeout=60) as response, target.open("wb") as output:
                while True:
                    chunk = response.read(1024 * 1024)
                    if not chunk:
                        break
                    output.write(chunk)
                    digest.update(chunk)
                    size += len(chunk)
            if size != expected_size or digest.hexdigest() != checksum:
                raise ENADownloadError(f"ENA size/MD5 validation failed for {name}")
        for name in files:
            (Path(temporary) / name).replace(output_dir / name)


def main():
    accession = sys.argv[1]
    if not re.fullmatch(r"(?:SRR|ERR|DRR)\d+", accession):
        raise ValueError(f"Invalid SRA run accession: {accession}")
    try:
        download(accession, Path.cwd())
    except (ENADownloadError, URLError, TimeoutError, ConnectionError, http.client.HTTPException,
            json.JSONDecodeError, UnicodeDecodeError) as error:
        message = f"ENA download failed for {accession}: {error}; falling back to SRA Toolkit"
        print(message, file=sys.stderr)
        Path("ena_failed.txt").write_text(message + "\n")
    else:
        print(f"ENA download and size/MD5 validation succeeded for {accession}")


if __name__ == "__main__":
    main()
