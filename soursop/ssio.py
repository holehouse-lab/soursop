##     _____  ____  _    _ _____   _____  ____  _____
##   / ____|/ __ \| |  | |  __ \ / ____|/ __ \|  __ \
##  | (___ | |  | | |  | | |__) | (___ | |  | | |__) |
##   \___ \| |  | | |  | |  _  / \___ \| |  | |  ___/
##   ____) | |__| | |__| | | \ \ ____) | |__| | |
##  |_____/ \____/ \____/|_|  \_\_____/ \____/|_|

## Alex Holehouse (Pappu Lab and Holehouse Lab) and Jared Lalmansing (Pappu lab)
## Simulation analysis package
## Copyright 2014 - 2026
##


"""
ssio contains helper functions for reporting information

"""


def warning_message(msg, with_frills=False):
    """Print a warning to standard output.

    This prints rather than raising a Python warning, so it is not affected
    by warning filters.

    Parameters
    ----------
    msg : str
        The message, printed after a ``WARNING:`` prefix.
    with_frills : bool, optional
        If True, print a decorative rule above and below. Default False.

    Returns
    -------
    None
    """
    if with_frills:
        print(
            "<>@<>@<>@<>@<>@<>@<>@<>@<>@<>@<>@<>@<>@<>@<>@<>@<>@<>@<>@<>@<>@<>@<>@<>@<>@<>@<>@<>@<>@<>@<>@<>@<>@<>@"
        )

    print("")
    print("WARNING: %s" % (msg))
    print("")
    if with_frills:
        print(
            "<>@<>@<>@<>@<>@<>@<>@<>@<>@<>@<>@<>@<>@<>@<>@<>@<>@<>@<>@<>@<>@<>@<>@<>@<>@<>@<>@<>@<>@<>@<>@<>@<>@<>@"
        )


def exception_message(msg, exception, with_frills=False, raise_exception=True):
    """Print an error to standard output and (by default) raise an exception.

    Parameters
    ----------
    msg : str
        The message, printed after an ``ERROR:`` prefix.
    exception : Exception
        The exception to raise once the message has been printed.
    with_frills : bool, optional
        If True, print a decorative rule above and below. Default False.
    raise_exception : bool, optional
        If True (default) raise ``exception``; if False only print.

    Returns
    -------
    None

    Raises
    ------
    Exception
        ``exception``, unless ``raise_exception`` is False.
    """

    if with_frills:
        print(
            "\n<>@<>@<>@<>@<>@<>@<>@<>@<>@<>@<>@<>@<>@<>@<>@<>@<>@<>@<>@<>@<>@<>@<>@<>@<>@<>@<>@<>@<>@<>@<>@<>@<>@<>@"
        )

    print("")
    print("ERROR: %s" % (msg))
    print("")
    if with_frills:
        print(
            "<>@<>@<>@<>@<>@<>@<>@<>@<>@<>@<>@<>@<>@<>@<>@<>@<>@<>@<>@<>@<>@<>@<>@<>@<>@<>@<>@<>@<>@<>@<>@<>@<>@<>@"
        )

    if raise_exception:
        raise exception


def debug_message(msg):
    """Print a debugging message to standard output.

    Parameters
    ----------
    msg : str
        The message, printed after a ``DEBUG:`` prefix.

    Returns
    -------
    None
    """
    print("")
    print("DEBUG: %s" % (msg))
    print("")


def status_message(msg, verbose):
    """Print a progress message to standard output if ``verbose`` is set.

    Parameters
    ----------
    msg : str
        The message, printed after a ``STATUS:`` prefix.
    verbose : bool
        The message is only printed if this is True.

    Returns
    -------
    None
    """
    if verbose:
        print("STATUS: %s" % (msg))
