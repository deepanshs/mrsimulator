"""Utility function module."""
import json
from urllib.parse import urlparse

from csdmpy.dependent_variable.download import download_file_from_url


__author__ = "Deepansh J. Srivastava"
__email__ = "srivastava.89@osu.edu"


def _is_url(filename) -> bool:
    """Return True if filename is a url to download. A scheme of one letter is the
    drive of an absolute Windows path, such as C:\\dir\\file.mrsim, and not a url."""
    scheme = urlparse(str(filename)).scheme
    return scheme not in ["file", ""] and len(scheme) > 1


def import_json(filename):
    if _is_url(filename):
        filename = download_file_from_url(filename)
    with open(filename, "rb") as f:
        content = f.read()
        return json.loads(str(content, encoding="UTF-8"))
