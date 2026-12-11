"""Convert conformers sequentially, sharing imports but isolating mutable state.

Each conversion forks from the unchanged parent after loading the converter.
The subprocess backend remains available for images that cannot be preloaded.
Keep this helper compatible with the Python runtime supplied by the image.
"""
from __future__ import print_function
import errno
import json
import os
import runpy
import subprocess
import sys
import traceback

try:
    from converter_native import install as install_native
except ImportError:
    install_native = None


def load_converter(script):
    if os.environ.get('CDPKIT_CONVERTER_MODE', 'fork') == 'subprocess' or not hasattr(os, 'fork'):
        return None
    # Rosetta derives its library path from sys.path[0], as when run as a script.
    previous = sys.path[0]
    sys.path[0] = os.path.dirname(os.path.abspath(script))
    try:
        entry = runpy.run_path(script, run_name='_conformer_converter')['main']
        if not callable(entry):
            raise TypeError('Converter main is not callable')
        if install_native is not None:
            namespace = getattr(entry, '__globals__', None)
            if namespace is None:
                namespace = entry.func_globals
            install_native(namespace)
        return entry
    except (Exception, SystemExit) as error:
        print('Converter preload unavailable; using fresh interpreters: {}'.format(error))
        return None
    finally:
        sys.path[0] = previous


def fork_conversion(entry, script, arguments, log):
    sys.stdout.flush()
    sys.stderr.flush()
    pid = os.fork()
    if pid == 0:
        status = 1
        try:
            os.dup2(log.fileno(), 1)
            os.dup2(log.fileno(), 2)
            sys.stdout = os.fdopen(os.dup(1), 'w')
            sys.stderr = os.fdopen(os.dup(2), 'w')
            sys.argv = [script] + arguments
            sys.path[0] = os.path.dirname(os.path.abspath(script))
            result = entry(arguments)
            status = 0 if result is None else int(result)
        except SystemExit as error:
            status = error.code if isinstance(error.code, int) else (0 if error.code is None else 1)
        except BaseException:
            traceback.print_exc()
        finally:
            sys.stdout.flush()
            sys.stderr.flush()
            os._exit(status if 0 <= status <= 255 else 1)
    while True:
        try:
            _, status = os.waitpid(pid, 0)
            break
        except OSError as error:
            if error.errno != errno.EINTR:
                raise
    return os.WEXITSTATUS(status) if os.WIFEXITED(status) else -os.WTERMSIG(status)


def convert(manifest, script, result_path):
    with open(manifest) as handle:
        jobs = json.load(handle)
    entry = load_converter(script)
    print('Converter backend: {}'.format('preloaded fork' if entry else 'subprocess'))
    results = {}
    for job in jobs:
        name = job['name']
        target = os.path.abspath(name + '.params')
        if os.path.exists(target):
            os.remove(target)
        arguments = [job['sdf'], '-n', name, '--keep-names', '--long-names', '--clobber', '--no-pdb']
        log_path = name + '.conversion.log'
        with open(log_path, 'wb') as log:
            try:
                if entry:
                    status = fork_conversion(entry, script, arguments, log)
                else:
                    status = subprocess.call([sys.executable, script] + arguments,
                                             stdout=log, stderr=subprocess.STDOUT)
            except OSError as error:
                log.write(str(error).encode('utf-8'))
                status = 127
        success = status == 0 and os.path.isfile(target) and os.path.getsize(target) > 0
        results[name] = success
        if not success:
            print('Conversion failed for {} (exit {})'.format(name, status))
            with open(log_path, 'rb') as log:
                log.seek(max(0, os.path.getsize(log_path)-2000))
                print(log.read().decode('utf-8', 'replace'))
    staging = result_path + '.partial'
    with open(staging, 'w') as handle:
        json.dump(results, handle)
        handle.flush()
        os.fsync(handle.fileno())
    os.rename(staging, result_path)
    print('Batch conversion: {}/{} conformers converted'.format(sum(results.values()), len(jobs)))
    return 0 if all(results.values()) else 1


if __name__ == '__main__':
    sys.exit(convert(*sys.argv[1:]))
