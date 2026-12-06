"""Finite, inclusive lower cutoffs for independent HGT evidence metrics."""
import argparse
import math

METRIC_CUTOFF_POLICY = 'finite-inclusive-zero-active-v1'

def nonnegative_threshold(value):
    """Finite nonnegative inclusive lower cutoff; zero remains active."""
    try:
        number = float(value)
    except (TypeError, ValueError):
        raise argparse.ArgumentTypeError('must be a finite number >= 0')
    if not math.isfinite(number) or number < 0:
        raise argparse.ArgumentTypeError('must be a finite number >= 0')
    return number

def percentage_threshold(value):
    number = nonnegative_threshold(value)
    if number > 100:
        raise argparse.ArgumentTypeError('must be between 0 and 100')
    return number

def metric_thresholds(minAI=0.0, minHU=0.0, minHBL=0.0, minCH=0.0):
    return (nonnegative_threshold(minAI), nonnegative_threshold(minHU),
            nonnegative_threshold(minHBL), percentage_threshold(minCH))

def _value(field, confidence=False):
    if not isinstance(field, str):
        return None
    before, sep, after = field.partition('(')
    if confidence:
        if not sep or ')' not in after:
            return None
        before = after.split(')', 1)[0]
    try:
        number = float(before)
    except (TypeError, ValueError):
        return None
    return number if math.isfinite(number) else None

def _check_percentage(value, name, reasons):
    if value is None:
        reasons.append('missing_or_nonfinite_' + name)
    elif not 0 <= value <= 100:
        reasons.append('invalid_percentage_' + name)

def metric_rejection_reasons(fields, thresholds):
    """Reject malformed/missing directional metrics and apply cutoffs.

    `-minCH` tests the sequence-confidence pair ``min(CHE, CHS)`` only.
    CHBL is branch-length noise (single-tree scale/clock) and is retained as a
    diagnostic value, but a missing/finite CHBL no longer vetoes clear sequence
    support.  All fields remain required for AI/hU/hBL; orphan rescue is the
    only route by which a missing AI/hU/hBL row may be restored.
    """
    if len(fields) != 3 or len(thresholds) != 4:
        return ['malformed_metrics']
    reasons = []

    # Directional main metrics: missing/nonfinite always fail, even at cutoff 0.
    # hBL is a signed relative branch-length contrast; a negative signed value is
    # directional noise, not active evidence. For comparison against a nonnegative
    # -minHBL cutoff it is therefore floored at 0.0 (raw value remains reported).
    for field, name, cutoff in zip(fields, ('AI', 'HU', 'HBL'), thresholds[:3]):
        number = _value(field)
        if number is None:
            reasons.append('missing_or_nonfinite_' + name)
        else:
            evidence_number = max(0.0, number) if name == 'HBL' else number
            if evidence_number < cutoff:
                reasons.append('below_min' + name)

    che = _value(fields[0], confidence=True)
    chs = _value(fields[1], confidence=True)
    chbl = _value(fields[2], confidence=True)

    _check_percentage(che, 'CHE', reasons)
    _check_percentage(chs, 'CHS', reasons)

    if che is not None and chs is not None and 0 <= che <= 100 and 0 <= chs <= 100:
        if min(che, chs) < thresholds[3]:
            reasons.append('below_minCH_sequence_support')

    # CHBL is scale/clock sensitive and no longer gates -minCH; malformed finite
    # CHBL is still flagged (never silently accepted as evidence).
    if chbl is not None and not 0 <= chbl <= 100:
        reasons.append('invalid_percentage_CHBL')

    return reasons

def passes_metric_thresholds(fields, thresholds):
    return not metric_rejection_reasons(fields, thresholds)
