"""Stream large public archives on Python 3.10 and later."""
import hashlib


def digest_stream(stream, algorithm):
    digest = hashlib.new(algorithm)
    for block in iter(lambda: stream.read(1024 * 1024), b""):
        digest.update(block)
    return digest
