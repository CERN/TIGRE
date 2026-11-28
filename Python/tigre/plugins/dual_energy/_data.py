import json
import os

_HERE = os.path.dirname(os.path.abspath(__file__))


def load_data(name):
    """Read one of the plugin's JSON data files.

    The single copy is in TIGRE's Common/data; setup.py copies it into the package's data
    folder. Running from a source folder that was not built, Common/data is read directly.
    """
    candidates = [
        os.path.join(_HERE, "data", name),
        os.path.join(_HERE, "..", "..", "..", "..", "Common", "data", name),
    ]
    for file in candidates:
        if os.path.isfile(file):
            with open(file, encoding="utf-8") as f:
                return json.load(f)
    raise FileNotFoundError("Dual-energy data not found: " + name + " (looked in " + ", ".join(candidates) + ")")
