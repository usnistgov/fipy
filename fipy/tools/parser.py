__docformat__ = 'restructuredtext'

import optparse
import sys, os

__all__ = ["parse"]

def parse(larg, action = None, type = None, default = None):
    """
    This is a wrapper function for the python `optparse` module.
    Unfortunately `optparse` does not allow command line arguments to
    be ignored. See the documentation for `optparse` for more
    details. Returns the argument value.

    Only options with the requested name should be passed to optparse.
    In particular, importing FiPy must not consume pytest's
    `--cache-clear` option (issue #895).

    >>> from unittest.mock import patch
    >>> with patch.object(sys, 'argv', ['script.py', '--cache-clear']):
    ...     print(parse('--cache', action='store_true', default=False))
    False
    >>> with patch.object(sys, 'argv', ['--cache', '--foreign=--cache']):
    ...     print(parse('--cache', action='store_true', default=False))
    False
    >>> with patch.object(sys, 'argv', ['script.py', '--cache-clear', '--cache']):
    ...     print(parse('--cache', action='store_true', default=False))
    True
    >>> with patch.object(sys, 'argv', ['script.py', '--', '--cache']):
    ...     print(parse('--cache', action='store_true', default=False))
    False
    >>> with patch.object(sys, 'argv', ['script.py', '--steps=12', '--steps-extra=9']):
    ...     print(parse('--steps', type='int', default=0))
    12

    Parameters
    ----------
    larg : str
        Argument to be parsed.
    action : {`'store'`, `'store_true'`, `'store_false'`, `'store_const'`, `'append'`, `'count'`, `'callback'`}
        Basic type of action to be taken when this argument is encountered at the command line.
        See https://docs.python.org/2/library/argparse.html#action
    type : type
        Type to which the command-line argument should be converted
    default
        Value produced if the argument is absent from the command line
    """
    sarg = None
    tmpparser = optparse.OptionParser(option_list = [
        optparse.make_option(sarg, larg, action = action, type = type, dest = 'dest', default = default)],
                                      conflict_handler = 'resolve')

##    optparse.make_option('-e', '--numberOfElements', action = 'store', type = 'int', dest = 'Nele', default = numberOfElements),
##    optparse.make_option('-n', '--numberOfSteps', action = 'store', type = 'int', dest = 'steps', default = numberOfSteps),
##    optparse.make_option('-p', '--quiet', action = 'store_true', dest = 'quiet', default = False),
##    optparse.make_option('-i', '--inline', action = 'store_true', dest = 'inline', default = False)])

    sysargs = []
    for arg in sys.argv[1:]:
        if arg == '--':
            break
        if arg.split('=', 1)[0] == larg:
            sysargs.append(arg)

    (options, args) = tmpparser.parse_args(sysargs)

    return options.dest

def _parseSolver():
    args = [s.lower() for s in sys.argv[1:]]
    # any command-line specified solver takes precedence over environment variables
    if '--trilinos' in args:
        return "trilinos"
    elif '--scipy' in args:
        return 'scipy'
    elif '--pyamgx' in args:
        return 'pyamgx'
    elif '--petsc' in args:
        return 'petsc'
    elif 'FIPY_SOLVERS' in os.environ:
        return os.environ['FIPY_SOLVERS'].lower()
    else:
        return None
