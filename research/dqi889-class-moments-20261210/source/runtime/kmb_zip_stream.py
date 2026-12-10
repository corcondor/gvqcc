"""Stream a ZIP member through the stock KickMix KMB reader on Windows."""

import ctypes as ct
from ctypes import wintypes
import hashlib
import json
from pathlib import Path
import subprocess
import sys
from uuid import uuid4
from full_tape import raw_tape


CHUNK = 1 << 20


def win_api():
    api = ct.WinDLL('kernel32', use_last_error=True)
    handle, dword = wintypes.HANDLE, wintypes.DWORD
    api.CreateNamedPipeW.argtypes = [wintypes.LPCWSTR, dword, dword, dword, dword, dword, dword, ct.c_void_p]
    api.CreateNamedPipeW.restype = handle
    api.ConnectNamedPipe.argtypes = [handle, ct.c_void_p]
    for name in ('CloseHandle', 'DisconnectNamedPipe', 'FlushFileBuffers'):
        getattr(api, name).argtypes = [handle]
    for name in ('ReadFile', 'WriteFile'):
        getattr(api, name).argtypes = [handle, ct.c_void_p, dword, ct.POINTER(dword), ct.c_void_p]
    return api


def transfer(mode, address, archive=None, member='dqi.kmb'):
    api = win_api()
    receive = mode == 'receive'
    # PIPE_REJECT_REMOTE_CLIENTS, one byte-mode, blocking local connection.
    pipe = api.CreateNamedPipeW(address, 1 if receive else 2, 8, 1, CHUNK, CHUNK, 5000, None)
    if pipe == ct.c_void_p(-1).value:
        raise ct.WinError(ct.get_last_error())
    digest = hashlib.sha256()
    count = 0
    actual = wintypes.DWORD()
    try:
        print('ready', flush=True)
        if not api.ConnectNamedPipe(pipe, None) and ct.get_last_error() != 535:
            raise ct.WinError(ct.get_last_error())
        if receive:
            buffer = ct.create_string_buffer(CHUNK)
            while api.ReadFile(pipe, buffer, CHUNK, ct.byref(actual), None) and actual.value:
                digest.update(memoryview(buffer).cast('B')[:actual.value])
                count += actual.value
            if ct.get_last_error() not in (0, 109, 232):
                raise ct.WinError(ct.get_last_error())
        else:
            with raw_tape(Path(archive), member) as source:
                while block := source.read(CHUNK):
                    if not api.WriteFile(pipe, ct.c_char_p(block), len(block), ct.byref(actual), None):
                        raise ct.WinError(ct.get_last_error())
                    if actual.value != len(block):
                        raise OSError('short KMB pipe write')
                    digest.update(block)
                    count += len(block)
            if not api.FlushFileBuffers(pipe):
                raise ct.WinError(ct.get_last_error())
    finally:
        api.DisconnectNamedPipe(pipe)
        api.CloseHandle(pipe)
    print(json.dumps(dict(bytes=count, sha256=digest.hexdigest())), flush=True)


def via_local_pipe(mode, operation, archive=None, member='dqi.kmb'):
    pipe = r'\\.\pipe\gvqcc-kmb-' + uuid4().hex
    cmd = [sys.executable, '-B', str(Path(__file__).resolve()), mode, pipe]
    if archive is not None:
        cmd += [str(Path(archive).resolve()), member or '-']
    with subprocess.Popen(cmd, stdout=subprocess.PIPE, text=True, creationflags=subprocess.CREATE_NO_WINDOW) as process:
        try:
            if process.stdout.readline().strip() != 'ready':
                raise OSError('the Windows KMB stream did not initialize')
            value = operation(pipe)
            remainder, _ = process.communicate()
            if process.returncode:
                raise OSError(f'KMB stream exited with code {process.returncode}')
            return value, json.loads(remainder)
        finally:
            if process.poll() is None:
                process.terminate()
                process.wait()


def load_zip(path, expected, member='dqi.kmb'):
    import kickmix as km

    circuit, receipt = via_local_pipe('send', lambda pipe: km.Circuit.from_file(pipe, format='kmb'), path, member)
    if receipt['sha256'] != expected:
        raise ValueError('streamed KMB SHA-256 did not match its expected identity')
    return circuit


def canonical_sha256(circuit):
    _, receipt = via_local_pipe('receive', lambda pipe: circuit.to_file(pipe, format='kmb'))
    return receipt['sha256']


if __name__ == '__main__':
    transfer(*sys.argv[1:])
