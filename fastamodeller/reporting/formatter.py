"""Plain-text report formatting."""

from __future__ import annotations

from ..generation.models import BatchReport, GenerationResult


def _indent(text: str, levels: int = 1) -> str:
    return f"{chr(9) * levels}{text}"


def _format_batch(report: BatchReport, nucleic: bool, sorted_symbols: list[str]) -> list[str]:
    header = "\tn\tid\tave_len\tsd_len\tambiguous"
    if nucleic:
        header += "\tgc"
    lines = ["BATCH", _indent(header)]
    row = (
        f"\t{report.sequence_num}\t{report.base_id}\t"
        f"{round(report.ave_len, 2)}\t{round(report.sd_len, 2)}\t"
        f"{round(report.ambiguous_fraction, 4)}"
    )
    if nucleic:
        row += f"\t{round(report.gc or 0.0, 4)}"
    lines.append(row)

    lines.append("COMPOSITION")
    lines.append(_indent("symbol\tproportion"))
    for symbol in sorted_symbols:
        if symbol in report.composition:
            lines.append(_indent(f"{symbol}\t{round(report.composition[symbol], 4)}"))

    lines.append("INSERTS")
    lines.append(_indent("n\tlen\tmut\tgaps\tsequence"))
    for (_, sequence, gaps, mutations), count in report.inserts.items():
        lines.append(_indent(f"{count}\t{len(sequence)}\t{mutations}\t{gaps}\t{sequence}"))

    lines.append("REPEATS")
    lines.append(_indent("n\tlen\treps\tsequence"))
    for (_, _pattern, reps, sequence), count in report.repeats.items():
        lines.append(_indent(f"{count}\t{len(sequence)}\t{reps}\t{sequence}"))

    return lines


def format_report(result: GenerationResult) -> list[str]:
    """Format a :class:`GenerationResult` as printable lines."""
    sequence_type = result.sequence_type
    sorted_symbols = sequence_type.sorted_symbols(
        set().union(*(set(report.composition) for report in result.reports))
        if result.reports
        else set()
    )
    lines = ["SEED", _indent(str(result.seed))]
    for report in result.reports:
        lines.extend(_format_batch(report, sequence_type.nucleic, sorted_symbols))
    return lines
