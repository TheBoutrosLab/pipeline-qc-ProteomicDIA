"""Read mzML files and stream Bruker timsTOF acquisitions with pyOpenMS."""

import sqlite3
import sys
from contextlib import closing
from pathlib import Path

import pyopenms as oms


FRAME_BATCH_SIZE = 32


def is_bruker(path):
    """Identify a Bruker acquisition directory from its path."""
    source = Path(path)
    return source.is_dir() and source.name.lower().endswith(".d")


def load_mzml(path):
    """Load one mzML into an OpenMS experiment."""
    experiment = oms.MSExperiment()
    oms.MzMLFile().load(str(path), experiment)
    return experiment


class SpectrumConsumer:
    """Forward borrowed OpenMS spectra to a callback during transform()."""

    def __init__(self, consume_spectrum):
        self.consume_spectrum = consume_spectrum

    def setExpectedSize(self, _spectra, _chromatograms):
        """The reader's estimated size does not affect streaming."""

    def setExperimentalSettings(self, _settings):
        """QC uses the fields on individual spectra."""

    def consumeSpectrum(self, spectrum):
        """Process the spectrum before OpenMS releases it."""
        self.consume_spectrum(spectrum)

    def consumeChromatogram(self, _chromatogram):
        """Bruker acquisitions do not emit chromatograms."""


class BrukerReader:
    """Decode Bruker spectra through a consumer or a bounded frame range."""

    def __init__(self, path):
        self.path = str(path)
        self.database = next(
            (db for name in ("analysis.tdf", "analysis.tsf")
             if (db := Path(path) / name).is_file()),
            None,
        )
        if self.database is None:
            raise ValueError(f"No analysis.tdf or analysis.tsf in {path}")
        if not hasattr(oms, "BrukerTimsFile"):
            raise RuntimeError("Bruker QC requires pyOpenMS with BrukerTimsFile support")
        self.reader = oms.BrukerTimsFile()

    def ms1_frame_ids(self):
        """Read the MS1 frame IDs in acquisition order without decoding peaks."""
        with closing(sqlite3.connect(self.database.resolve().as_uri() + "?mode=ro",
                                     uri=True)) as connection:
            return [row[0] for row in connection.execute(
                "SELECT Id FROM Frames WHERE MsMsType = 0 ORDER BY Id"
            )]

    def batch_ranges(self, ms1_only):
        """Yield inclusive frame ranges for the bounded-load fallback."""
        with closing(sqlite3.connect(self.database.resolve().as_uri() + "?mode=ro",
                                     uri=True)) as connection:
            first, last = connection.execute("SELECT MIN(Id), MAX(Id) FROM Frames").fetchone()
            # A DDA precursor can span frames. Loading slices could split that spectrum.
            if not ms1_only and self.database.suffix == ".tdf" and connection.execute(
                "SELECT 1 FROM Frames WHERE MsMsType NOT IN (0, 9) LIMIT 1"
            ).fetchone():
                raise RuntimeError("Bruker DDA QC requires BrukerTimsFile.transform()")
        if first is not None:
            for start in range(first, last + 1, FRAME_BATCH_SIZE):
                yield start, min(start + FRAME_BATCH_SIZE - 1, last)

    def read(self, consume_spectrum, *, ms1_only=False, frame_ranges=None):
        """Emit spectra in order using the same OpenMS export mode as full load."""
        config = oms.BrukerTimsFile.Config()
        streaming = callable(getattr(self.reader, "transform", None))
        fields = []
        if ms1_only:
            fields.append("load_ms2")
        if frame_ranges is not None or not streaming:
            fields.extend(("frame_id_min", "frame_id_max"))
        missing = [field for field in fields if not hasattr(config, field)]
        if missing:
            raise RuntimeError(
                f"Bruker QC needs pyOpenMS with BrukerTimsFile.Config support for "
                f"{', '.join(missing)}. Use the lab's pyOpenMS 3.7.0 image."
            )
        if ms1_only:
            config.load_ms2 = False
        mode = "streaming transform" if streaming else "bounded frame loads"
        print(f"Bruker QC reader: OpenMS {mode}", file=sys.stderr)
        consumer = SpectrumConsumer(consume_spectrum)
        if frame_ranges is None:
            if streaming:
                self.reader.transform(self.path, consumer, config)
                return
            frame_ranges = self.batch_ranges(ms1_only)
        for start, end in frame_ranges:
            config.frame_id_min = start
            config.frame_id_max = end
            if streaming:
                self.reader.transform(self.path, consumer, config)
            else:
                experiment = self.reader.load(self.path, config)
                for index in range(experiment.getNrSpectra()):
                    consume_spectrum(experiment.getSpectrum(index))
                del experiment
