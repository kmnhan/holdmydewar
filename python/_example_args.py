"""Validate numeric settings for the holdmydewar example commands."""

import math
from argparse import ArgumentTypeError
from pathlib import Path

EXAMPLES = Path(__file__).resolve().parents[1] / "examples"


def finite_number(text):
    try:
        value = float(text)
    except ValueError:
        raise ArgumentTypeError("Specify a number.") from None
    if not math.isfinite(value):
        raise ArgumentTypeError("Specify a finite number.")
    return value


def positive_number(text):
    value = finite_number(text)
    if value <= 0:
        raise ArgumentTypeError("Specify a value greater than zero.")
    return value


def ray_count(text):
    try:
        value = int(text)
    except ValueError:
        raise ArgumentTypeError("Specify an integer.") from None
    if value < 2:
        raise ArgumentTypeError("Specify two or more ray histories.")
    return value
