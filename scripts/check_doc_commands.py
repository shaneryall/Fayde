#!/usr/bin/env python3
"""Check that every `fayde` command in the documentation exists and uses only real options.

    python3 scripts/check_doc_commands.py path/to/fayde

Reads the `bash` code blocks of README.md, the crate READMEs and docs/**/*.md. For each line that
runs `fayde`, it finds the subcommand and checks that `fayde SUBCOMMAND --help` lists every option
the line uses. Exit status 1 when a command or an option is unknown, so a renamed option can't
leave the documentation behind.
"""
import pathlib
import re
import subprocess
import sys

ROOT = pathlib.Path(__file__).resolve().parent.parent
GROUPS = {"index", "catalog"}  # commands with subcommands of their own


def blocks(path):
    text = path.read_text(encoding="utf-8")
    for m in re.finditer(r"```bash\n(.*?)```", text, re.S):
        yield m.start(), m.group(1).replace("\\\n", " ")


def commands(path):
    text = path.read_text(encoding="utf-8")
    for start, block in blocks(path):
        line_no = text.count("\n", 0, start) + 2
        for line in block.splitlines():
            words = line.split()
            if words and words[0] == "fayde":
                yield line_no, words
            line_no += 1


def help_text(fayde, cmd, cache={}):
    if cmd not in cache:
        run = subprocess.run([fayde, *cmd, "--help"], capture_output=True, text=True)
        cache[cmd] = (run.returncode, run.stdout + run.stderr)
    return cache[cmd]


def main():
    fayde = sys.argv[1]
    files = [ROOT / "README.md", *sorted(ROOT.glob("crates/*/README.md")), *sorted(ROOT.glob("docs/**/*.md"))]
    problems = checked = 0
    for path in files:
        for line_no, words in commands(path):
            args = words[1:]
            if not args or args[0].startswith("-"):
                continue
            cmd = tuple(args[:2]) if args[0] in GROUPS and len(args) > 1 else (args[0],)
            code, text = help_text(fayde, cmd)
            where = f"{path.relative_to(ROOT)}:{line_no}"
            checked += 1
            # An unknown subcommand prints the general usage, so look for the command in the text.
            if code != 0 or f"fayde {' '.join(cmd)}" not in text:
                print(f"{where}: `fayde {' '.join(cmd)}` is not a command")
                problems += 1
                continue
            for word in args:
                opt = word.split("=", 1)[0]
                if re.fullmatch(r"--[a-z0-9][a-z0-9-]*", opt) and not re.search(re.escape(opt) + r"(?![a-z0-9-])", text):
                    print(f"{where}: `fayde {' '.join(cmd)}` has no option {opt}")
                    problems += 1
    print(f"{checked} documented commands checked, {problems} problems")
    return 1 if problems else 0


if __name__ == "__main__":
    sys.exit(main())
