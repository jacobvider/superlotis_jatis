import numpy as np
from pathlib import Path

DATA_DIR = Path(__file__).parent

EXPTIMES = ["10s", "15s", "30s", "45s", "60s", "1minexp"]

filters = {}
refs = {}
darks = {}


def load_files(files):
    data = []

    for file in files:
        try:
            arr = np.loadtxt(file, skiprows=14)
            data.append(arr)

        except ValueError:
            print(f"Skipping file with different format: {file.name}")

    return data


def is_reference(file):
    name = file.name.lower()
    return "ref" in name or "reference" in name


for folder in DATA_DIR.iterdir():

    if not folder.is_dir():
        continue

    name = folder.name
    all_files = sorted(folder.glob("*.txt"))

    # Dark files
    if name == "darks":
        for exptime in EXPTIMES:
            files = [
                file for file in all_files
                if exptime in file.name
            ]

            darks[exptime] = load_files(files)

        continue

    # Filter measurements
    filter_files = [
        file for file in all_files
        if not is_reference(file)
    ]

    # Reference measurements
    ref_files = [
        file for file in all_files
        if is_reference(file)
    ]

    filters[name] = {}
    refs[name] = {}

    for exptime in EXPTIMES:

        filter_paths = [
            file for file in filter_files
            if exptime in file.name
        ]

        ref_paths = [
            file for file in ref_files
            if exptime in file.name
        ]

        filters[name][exptime] = load_files(filter_paths)
        refs[name][exptime] = load_files(ref_paths)