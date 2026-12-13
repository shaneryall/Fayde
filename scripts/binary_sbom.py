"""Write a CycloneDX inventory for the fayde executable and its target platform."""

import argparse
import json
from pathlib import Path
import subprocess


def inventory(target):
    subprocess.run(
        ["cargo", "cyclonedx", "--describe", "binaries", "--format", "json",
         "--spec-version", "1.5", "--target", target], check=True,
    )
    source = Path("crates/fayde-cli/fayde_bin.cdx.json")
    bom = json.loads(source.read_text(encoding="utf-8"))
    root = bom["metadata"]["component"]
    if root["name"] != "fayde" or not bom["components"]:
        raise ValueError("expected the fayde binary and its dependencies")
    # Cargo uses absolute checkout paths as IDs for local crates. Replace the same
    # IDs in the component list and the dependency graph so the references agree.
    ids = {}
    for item in [root, *bom["components"]]:
        ref = item["bom-ref"]
        if ref.startswith("path+file:"):
            item["purl"] = item["purl"].split("?", 1)[0]
            ids[ref] = item["bom-ref"] = item["purl"]
    for edge in bom["dependencies"]:
        edge["ref"] = ids.get(edge["ref"], edge["ref"])
        edge["dependsOn"] = [ids.get(dep, dep) for dep in edge.get("dependsOn", [])]
    text = json.dumps(bom, indent=2)
    if "path+file:" in text:
        raise ValueError("unresolved local crate in the dependency inventory")
    return text + "\n"


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("target")
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    args.output.write_text(inventory(args.target), encoding="utf-8")
