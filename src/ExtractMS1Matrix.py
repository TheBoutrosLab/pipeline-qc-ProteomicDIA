#!/usr/bin/env python3
"""Extract a bounded, reproducible MS1 peak matrix for a 3D stick spectrum."""

import argparse
import csv
import heapq
import json
import math
from dataclasses import dataclass
from pathlib import Path

import pyopenms as oms

from AcquisitionReader import FRAME_BATCH_SIZE, BrukerReader, is_bruker, load_mzml


def evenly_spaced_indices(count, limit):
    """Choose MS1 scans across the complete run, including both endpoints."""
    if limit == 0 or count <= limit:
        return range(count)
    if limit == 1:
        return [count // 2]
    return [round(i * (count - 1) / (limit - 1)) for i in range(limit)]


def selected_frame_ranges(frame_ids, indices):
    """Combine neighboring selected MS1 frames without including other MS1 frames."""
    start = previous = indices[0]
    for index in indices[1:]:
        if index != previous + 1 or frame_ids[index] - frame_ids[start] >= FRAME_BATCH_SIZE:
            yield frame_ids[start], frame_ids[previous]
            start = index
        previous = index
    yield frame_ids[start], frame_ids[previous]


def visit_bruker_ms1_spectra(path, max_scans, consume_spectrum):
    """Stream MS1 frames once and forward only the selected spectra."""
    reader = BrukerReader(path)
    frame_ids = reader.ms1_frame_ids()
    total_scans = len(frame_ids)
    if not total_scans:
        raise ValueError('Bruker .d acquisition has no MS1 spectra')

    indices = evenly_spaced_indices(total_scans, max_scans)
    if len(indices) == total_scans:
        reader.read(consume_spectrum, ms1_only=True)
    else:
        selected_frames = {f'frame={frame_ids[index]}' for index in indices}

        def consume_selected_spectrum(spectrum):
            """Read the frame ID from the OpenMS native ID before visiting peaks."""
            if spectrum.getNativeID().partition(' ')[0] in selected_frames:
                consume_spectrum(spectrum)

        reader.read(
            consume_spectrum=consume_selected_spectrum,
            ms1_only=True,
            fallback_frame_ranges=selected_frame_ranges(frame_ids, indices),
        )
    return total_scans


def visit_ms1_spectra(path, max_scans, consume_spectrum):
    """Visit selected MS1 spectra and return the total MS1 count."""
    if is_bruker(path):
        return visit_bruker_ms1_spectra(path, max_scans, consume_spectrum)

    ondisk = oms.OnDiscMSExperiment()
    if ondisk.openFile(str(path)):
        metadata = ondisk.getMetaData()
        indices = [i for i in range(ondisk.getNrSpectra())
                   if metadata.getSpectrum(i).getMSLevel() == 1]
        get_spectrum = ondisk.getSpectrum
    else:
        experiment = load_mzml(path)
        get_spectrum = experiment.getSpectrum
        indices = [i for i in range(experiment.getNrSpectra())
                   if get_spectrum(i).getMSLevel() == 1]
    if not indices:
        raise ValueError('mzML has no MS1 spectra')
    for index in evenly_spaced_indices(len(indices), max_scans):
        consume_spectrum(get_spectrum(indices[index]))
    return len(indices)


def extract_peaks(spectrum, mz_min, mz_max, peaks_per_scan):
    """Retain the strongest valid peaks from one spectrum."""
    mz_values, intensities = spectrum.get_peaks()
    valid = ((float(intensity), float(mz)) for mz, intensity
             in zip(mz_values, intensities)
             if math.isfinite(float(mz)) and math.isfinite(float(intensity))
             and mz_min <= float(mz) <= mz_max and float(intensity) > 0)
    return heapq.nlargest(peaks_per_scan, valid)


@dataclass
class MatrixSummary:
    """Track the scans and peaks written to one matrix."""

    selected_scans: int = 0
    peak_count: int = 0
    rt_min_sec: float = math.inf
    rt_max_sec: float = -math.inf


def validate_selection(mz_min, mz_max, peaks_per_scan, max_scans):
    """Reject invalid selection limits before opening the acquisition."""
    if max_scans < 0:
        raise ValueError('max-scans must be nonnegative (0 selects all MS1 scans)')
    if not (math.isfinite(mz_min) and math.isfinite(mz_max) and mz_min < mz_max and
            peaks_per_scan > 0):
        raise ValueError('Invalid MS1 peak-selection limits')


class MS1MatrixExtractor:
    """Select MS1 peaks and publish a matrix with its selection settings."""

    def __init__(
        self,
        input_path,
        sample_name,
        fraction_id,
        mz_min,
        mz_max,
        max_scans,
        peaks_per_scan,
    ):
        self.input_path = input_path
        self.sample_name = sample_name
        self.fraction_id = fraction_id
        self.mz_min = mz_min
        self.mz_max = mz_max
        self.max_scans = max_scans
        self.peaks_per_scan = peaks_per_scan

    def write_matrix(self, path):
        """Write selected peaks as they are read and retain only summary statistics."""
        summary = MatrixSummary()
        with open(path, 'w', newline='', encoding='utf-8') as handle:
            writer = csv.writer(handle, delimiter='\t')
            writer.writerow(['scan_index', 'rt_sec', 'mz', 'intensity'])

            def write_spectrum(spectrum):
                rt = float(spectrum.getRT())
                if not math.isfinite(rt):
                    return
                peaks = extract_peaks(spectrum, self.mz_min, self.mz_max, self.peaks_per_scan)
                for intensity, mz in peaks:
                    writer.writerow([summary.selected_scans, f'{rt:.6f}',
                                     f'{mz:.6f}', f'{intensity:.9g}'])
                summary.selected_scans += 1
                summary.peak_count += len(peaks)
                if peaks:
                    summary.rt_min_sec = min(summary.rt_min_sec, rt)
                    summary.rt_max_sec = max(summary.rt_max_sec, rt)

            total_scans = visit_ms1_spectra(self.input_path, self.max_scans, write_spectrum)
        if not summary.peak_count:
            raise ValueError('No positive MS1 peaks within the selected m/z range')
        return total_scans, summary

    def write_metadata(self, path, total_scans, summary):
        """Record acquisition coverage and peak-selection limits."""
        metadata = {
            'sample_name': self.sample_name,
            'fraction_id': self.fraction_id,
            'total_ms1_scans': total_scans,
            'selected_ms1_scans': summary.selected_scans,
            'selected_peaks': summary.peak_count,
            'rt_min_sec': summary.rt_min_sec,
            'rt_max_sec': summary.rt_max_sec,
            'mz_min': self.mz_min,
            'mz_max': self.mz_max,
            'max_scans': self.max_scans,
            'peaks_per_scan': self.peaks_per_scan,
            'selection_mode': ('all' if self.max_scans == 0 or total_scans <= self.max_scans
                               else 'evenly_spaced'),
            'selection': ('MS1 scans across the run; strongest positive peaks '
                          'per selected scan within the m/z range'),
        }
        Path(path).write_text(json.dumps(metadata, indent=2) + '\n', encoding='utf-8')

    def run(self, matrix_path, metadata_path):
        """Load one acquisition, select its peaks, and write both files."""
        validate_selection(
            mz_min=self.mz_min,
            mz_max=self.mz_max,
            peaks_per_scan=self.peaks_per_scan,
            max_scans=self.max_scans,
        )
        total_scans, summary = self.write_matrix(matrix_path)
        self.write_metadata(
            path=metadata_path,
            total_scans=total_scans,
            summary=summary,
        )


def main():
    """Parse arguments and extract one MS1 peak matrix."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input', required=True)
    parser.add_argument('--sample-name', required=True)
    parser.add_argument('--fraction-id', required=True)
    parser.add_argument('--matrix', required=True)
    parser.add_argument('--metadata', required=True)
    parser.add_argument('--mz-min', type=float, default=300.0)
    parser.add_argument('--mz-max', type=float, default=1200.0)
    parser.add_argument('--max-scans', type=int, default=350, help='0 selects all MS1 scans')
    parser.add_argument('--peaks-per-scan', type=int, default=120)
    args = parser.parse_args()
    extractor = MS1MatrixExtractor(
        input_path=args.input,
        sample_name=args.sample_name,
        fraction_id=args.fraction_id,
        mz_min=args.mz_min,
        mz_max=args.mz_max,
        max_scans=args.max_scans,
        peaks_per_scan=args.peaks_per_scan,
    )
    extractor.run(args.matrix, args.metadata)


if __name__ == '__main__':
    main()
