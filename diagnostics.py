"""
Error types and a collector for non-fatal problems ("soft failures").

Hard failures (an external program crashes, hangs, exits abnormally, or writes no
output; mass becomes negative; an input file cannot be updated) raise a WOWError
subclass with a message saying what went wrong and where.

Soft failures (the program ran but reported a problem the model already has a
fallback for, e.g. EQ6 could not finish its reaction path, or Perple_X returned
no bulk assemblage) are recorded with warn(). Every occurrence is counted; the
first few of each category are printed, then they are only counted. Call
summary() at the end of a run to see the totals.
"""
from collections import Counter, defaultdict

# How many occurrences of each category to print before going quiet.
PRINT_LIMIT = 3
# How many occurrences of each category to keep (with context) for inspection.
KEEP_LIMIT = 50


class WOWError(RuntimeError):
    """Base class for all errors raised deliberately by WOW."""


class ExternalToolError(WOWError):
    """Rcrust/Perple_X or EQ3/6 failed to run or to produce usable output."""


class InputFileError(WOWError):
    """A template/input file for an external tool could not be updated."""


class MassBalanceError(WOWError):
    """Mass became negative, vanished, or was created."""


class InvalidStateError(WOWError):
    """The model reached a state it cannot continue from."""


_counts = Counter()
_examples = defaultdict(list)
context = {}  # set by the model, e.g. {"step": k}; attached to every warning


def warn(category, message, **ctx):
    """Record a soft failure. Prints the first PRINT_LIMIT of each category."""
    _counts[category] += 1
    n = _counts[category]
    full = dict(context)
    full.update(ctx)
    if len(_examples[category]) < KEEP_LIMIT:
        _examples[category].append({"message": message, **full})
    if n <= PRINT_LIMIT:
        where = ", ".join(f"{k}={v}" for k, v in full.items())
        print(f"WOW warning [{category}] {message}" + (f" ({where})" if where else ""))
        if n == PRINT_LIMIT:
            print(f"WOW warning [{category}] further occurrences are counted, "
                  f"not printed; see diagnostics.summary()")


def summary():
    """Counts and stored examples of every soft failure so far."""
    return {"counts": dict(_counts), "examples": {k: list(v) for k, v in _examples.items()}}


def reset():
    _counts.clear()
    _examples.clear()
    context.clear()
