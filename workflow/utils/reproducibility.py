"""Per-run environment snapshots for TotalRNA (Snakemake 9, file-based Conda).

Save as workflow/utils/reproducibility.py. At top level in workflow/Snakefile,
after defining RESULTS_DIR, use the following (merge existing hooks if needed):

    from utils.reproducibility import RunEnvironments
    _env_record = RunEnvironments()

    onstart:
        _env_record.start(workflow, RESULTS_DIR)

    onsuccess:
        _env_record.finish(workflow, "success")

    onerror:
        _env_record.finish(workflow, "failed")

Directory names use YYYY-MM-DD_HH-MM-SS_<commit>_<random> in UTC.
The full SHA, checkout status, repository name and GitHub links are recorded
at startup in run.json. GitHub links use origin (or a sole alternate remote).
With no recognized GitHub remote, the checkout name is used and links are null.
A dirty checkout may differ from its HEAD. No local changes are archived.
Without a readable commit the directory contains "nogit".

No separate Snakemake target or per-rule changes. Uses Snakemake DAG internals,
tested with 9.27.2. Assumes fixed local Conda prefixes for the duration of a run.
The inventory lists installed packages, not every executable invoked. Rules
scheduled but not completed may appear. This does not reattribute old outputs.
Explicit files cover Conda packages on this platform. Pip-only packages, external
programs and databases require separate handling. Review paths, channels, YAML
and deployment scripts before sharing. Treat the results directory as private.
"""
from collections import Counter
import csv
from datetime import datetime, timezone
from hashlib import sha256
from importlib import metadata
import json
import os
from pathlib import Path
import platform
import re
import shutil
import subprocess
import sys
from urllib.parse import urlsplit
from uuid import uuid4

import yaml


def now():
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def github_repository(remote):
    """Build a clean browser URL without saving Git credentials or URL parameters."""
    remote = remote.strip()
    if "://" not in remote:
        # Handle Git's scp-style syntax, e.g. git@github.com:owner/project.git.
        match = re.fullmatch(r"(?:[^@/:]+@)?github[.]com:(.+)", remote, re.I)
        if not match:
            return None
        remote = "ssh://github.com/" + match.group(1)
    parsed = urlsplit(remote)
    if parsed.scheme not in {"https", "http", "ssh", "git"} or parsed.hostname not in {
        "github.com", "www.github.com", "ssh.github.com"
    }:
        return None
    parts = parsed.path.strip("/").split("/")
    if len(parts) != 2:
        return None
    owner, name = parts[0], parts[1].removesuffix(".git")
    if any(p in {".", ".."} or not re.fullmatch(r"[a-zA-Z0-9_.-]+", p)
           for p in (owner, name)):
        return None
    return name, f"https://github.com/{owner}/{name}"


def workflow_git(basedir):
    """Read Git metadata in the workflow checkout, independent of the run directory."""
    data = {"repository_name": None, "repository_url": None, "commit_url": None,
            "commit": None, "short_commit": "nogit", "branch": None,
            "dirty": None, "tracked_changes": None, "untracked": None}
    env = os.environ.copy()
    # Do not let an inherited repository or index redirect Git to another checkout.
    for key in ("GIT_DIR", "GIT_WORK_TREE", "GIT_INDEX_FILE", "GIT_COMMON_DIR",
                "GIT_OBJECT_DIRECTORY", "GIT_ALTERNATE_OBJECT_DIRECTORIES"):
        env.pop(key, None)

    def git(*args):
        return subprocess.run(
            ["git", "--no-optional-locks", "-C", str(basedir), *args],
            stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True,
            errors="replace", timeout=15, check=True, env=env,
        ).stdout.rstrip("\n")

    try:
        data["repository_name"] = Path(git("rev-parse", "--show-toplevel")).name
        remotes = git("remote").splitlines()
        selected = "origin" if "origin" in remotes else (
            remotes[0] if len(remotes) == 1 else None
        )
        if selected:
            raw = git("config", "--get", f"remote.{selected}.url")
            repo = github_repository(raw)
            if repo:
                data["repository_name"], data["repository_url"] = repo
    except (OSError, ValueError, subprocess.SubprocessError):
        pass  # Remote metadata is optional and does not affect commit capture.

    try:
        commit = git("rev-parse", "--verify", "HEAD^{commit}")
        if not re.fullmatch(r"[a-f0-9]{40}|[a-f0-9]{64}", commit):
            raise ValueError("Unexpected Git commit ID")
        data.update(commit=commit, short_commit=commit[:7])
        if data["repository_url"]:
            data["commit_url"] = f"{data['repository_url']}/commit/{commit}"
    except (OSError, ValueError, subprocess.SubprocessError):
        data["note"] = "Could not read the workflow Git commit. Using nogit."
        return data

    try:
        data["branch"] = git("branch", "--show-current") or None
    except (OSError, subprocess.SubprocessError):
        pass  # Detached HEAD or Git without --show-current.
    try:
        # Count tracked changes separately from untracked output directories.
        status = git("status", "--porcelain=v1", "--untracked-files=normal").splitlines()
        data.update(dirty=bool(status),
                    tracked_changes=any(not row.startswith("?? ") for row in status),
                    untracked=any(row.startswith("?? ") for row in status))
    except (OSError, subprocess.SubprocessError):
        data["note"] = "Commit captured, but Git working-tree status is unknown."
    return data


def write(path, text):
    tmp = path.with_name(path.name + ".tmp")
    tmp.write_text(text, encoding="utf-8")
    tmp.replace(path)


def table(path, header, rows):
    tmp = path.with_name(path.name + ".tmp")
    with tmp.open("w", encoding="utf-8", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)
    tmp.replace(path)


def conda(*args):
    p = subprocess.run(["conda", *map(str, args)], capture_output=True,
                       text=True, timeout=120, check=True)
    return p.stdout


def declared_names(raw):
    """Recognize common YAML MatchSpecs. Always retain the full original YAML."""
    names = set()
    for spec in (yaml.safe_load(raw) or {}).get("dependencies", []):
        if isinstance(spec, str):
            m = re.match(r"[\w.-]+", spec.rsplit("::", 1)[-1].strip())
            if m:
                names.add(m.group().lower())
        elif isinstance(spec, dict):
            for req in spec.get("pip", []):
                m = re.match(r"[\w.-]+", str(req).strip())
                if m:
                    names.add(m.group().lower())
    return names


class RunEnvironments:
    def __init__(self):
        self.root = None
        self.exports = {}
        self.sources = {}
        self.counts = {}
        self.notes = []
        self.info = {}

    def warn(self, message):
        if message not in self.notes:
            self.notes.append(message)
            print("[TotalRNA provenance] WARNING", message, file=sys.stderr)

    def start(self, workflow, results_dir):
        try:
            started = datetime.now(timezone.utc)
            git_info = workflow_git(workflow.basedir)
            self.info["git"] = git_info
            if "note" in git_info:
                self.warn(git_info["note"])
            timestamp = started.strftime("%Y-%m-%d_%H-%M-%S")
            run_id = f"{timestamp}_{git_info['short_commit']}_{uuid4().hex[:10]}"
            dest = Path(results_dir).resolve() / "Reproducibility" / run_id
            dest.mkdir(mode=0o700, parents=True, exist_ok=False)
            self.root = dest
            print("[TotalRNA provenance]", dest, file=sys.stderr)
            self.info.update(run_id=run_id, started_utc=started.isoformat(timespec="seconds"),
                             status="running",
                             python=platform.python_version(), platform=platform.platform(),
                             snakemake=metadata.version("snakemake"), controller_prefix=sys.prefix)
            if shutil.which("conda"):
                try:
                    self.info["conda"] = conda("--version").strip()
                except Exception as exc:
                    self.warn(f"Conda version lookup failed: {exc}")
            if (Path(sys.prefix) / "conda-meta").is_dir():
                self.export(Path(sys.prefix).resolve(), "controller")
            rows = sorted((d.metadata.get("Name") or "unknown", d.version or "")
                          for d in metadata.distributions())
            table(dest / "controller_python.tsv", ["distribution", "version"], rows)
        except Exception as exc:
            self.warn(f"Startup capture failed: {exc}")
        self.snapshot(workflow, "start")

    def finish(self, workflow, status):
        self.info.update(status=status, finished_utc=now())
        self.snapshot(workflow, "end")

    def export(self, prefix, key):
        """One snapshot per resolved prefix. Never activate or change a prefix."""
        if prefix in self.exports:
            return self.exports[prefix]["id"]
        folder = self.root / "environments" / key
        folder.mkdir(parents=True, exist_ok=True)
        record = dict(id=key, packages=[], explicit="missing", declared=set(), captured=now())
        self.exports[prefix] = record
        if not (prefix / "conda-meta").is_dir():
            self.warn(f"{key}: no conda-meta at {prefix}")
            return key
        try:
            data = json.loads(conda("list", "--prefix", prefix, "--json"))
            if not isinstance(data, list) or not data or not all(
                    isinstance(p, dict) and "name" in p and "version" in p for p in data):
                raise ValueError("Unexpected or empty Conda package inventory")
            record["packages"] = data
            write(folder / "packages.json", json.dumps(data, indent=2) + "\n")
        except Exception as exc:
            self.warn(f"{key}: package inventory failed: {exc}")
        try:
            args = ("list", "--prefix", prefix, "--explicit")
            try:
                explicit = conda(*args, "--sha256")
            except subprocess.CalledProcessError:
                explicit = conda(*args)
            lines = [s.strip() for s in explicit.splitlines() if s.strip() and not s.startswith("#")]
            if len(lines) < 2 or lines[0] != "@EXPLICIT":
                raise ValueError("Invalid or empty @EXPLICIT export")
            write(folder / "explicit.txt", explicit)
            record["explicit"] = ("sha256" if all(re.search(r"#[a-fA-F0-9]{64}$", s)
                                                  for s in lines[1:]) else "unverified_hashes")
        except Exception as exc:
            self.warn(f"{key}: explicit export failed: {exc}")
        return key

    def identify(self, env):
        if env.file is None or getattr(env, "container_img_url", None):
            self.warn("Named, external or container environments need separate tracking.")
            return "unsupported", str(env.file or "")
        prefix = Path(env.address).resolve()
        source = str(env.file)
        key = self.export(prefix, "env_" + sha256(str(prefix).encode()).hexdigest()[:12])
        if (key, source) not in self.sources:
            raw = env.content
            tag = sha256(source.encode()).hexdigest()[:12]
            folder = self.root / "environments" / key
            name = f"requested_{tag}.yaml"
            (folder / name).write_bytes(raw)
            self.sources[key, source] = (name, sha256(raw).hexdigest())
            self.exports[prefix]["declared"].update(declared_names(raw))
            for attr, suffix in (("content_pin", "pin.txt"), ("content_deploy", "post-deploy.sh")):
                content = getattr(env, attr, None)
                if content:
                    (folder / f"requested_{tag}.{suffix}").write_bytes(content)
        return key, source

    def scan(self, workflow, phase):
        # Isolate access to Snakemake's internal job API here.
        dag = workflow.dag
        methods = workflow.deployment_settings.deployment_method
        enabled = any(str(getattr(m, "name", m)).lower() == "conda" for m in methods)
        self.info["conda_deployment"] = enabled
        if not enabled:
            self.warn("Conda deployment disabled. Rule YAMLs do not establish installed versions.")
            return

        scheduled, completed, cache = Counter(), Counter(), {}
        # Snakemake recomputes needrun after each checkpoint. Preserve finished
        # jobs still in the DAG, including the checkpoint itself.
        selected = set(dag.needrun_jobs(exclude_finished=False))
        if phase == "end":
            selected.update(dag.finished_jobs)
        for job in selected:
            env = job.conda_env
            if env is None:
                if job.conda_env_spec is not None:
                    self.warn(f"{job.rule.name}: unresolved Conda environment")
                continue
            if id(env) not in cache:
                try:
                    cache[id(env)] = self.identify(env)
                except Exception as exc:
                    self.warn(f"{job.rule.name}: cannot resolve environment: {exc}")
                    cache[id(env)] = ("unresolved", "")
            identity = (job.rule.name, *cache[id(env)])
            scheduled[identity] += 1
            if dag.finished(job):
                completed[identity] += 1
        self.counts[phase] = (scheduled, completed)

    def snapshot(self, workflow, phase):
        if self.root is None:
            return
        try:
            self.scan(workflow, phase)
        except Exception as exc:
            self.warn(f"DAG capture failed at {phase}: {exc}")
        try:
            self.save()
        except Exception as exc:
            self.warn(f"Snapshot write failed: {exc}")

    def save(self):
        rows, packages = [], []
        for prefix, rec in self.exports.items():
            key = rec["id"]
            rows.append((key, str(prefix), rec["captured"], len(rec["packages"]), rec["explicit"]))
            for p in rec["packages"]:
                packages.append((key, p["name"], p["version"], p.get("build_string") or p.get("build", ""),
                                 p.get("channel", ""), p.get("platform") or p.get("subdir", ""),
                                 "yes" if p["name"].lower() in rec["declared"] else ""))
        table(self.root / "environments.tsv",
              ["env_id", "prefix", "captured_utc", "package_count", "explicit"], sorted(rows))
        header = ["env_id", "package", "version", "build", "channel", "platform", "named_in_yaml"]
        packages.sort(key=lambda row: (row[0], row[1]))
        table(self.root / "software_versions.tsv", header, packages)
        table(self.root / "declared_versions.tsv", header, [row for row in packages if row[-1]])
        table(self.root / "sources.tsv", ["env_id", "original_yaml", "saved_yaml", "sha256"],
              [(*k, *v) for k, v in sorted(self.sources.items())])
        table(self.root / "rule_environments.tsv",
              ["phase", "rule", "env_id", "original_yaml", "selected_jobs", "finished_jobs"],
              [(phase, *k, counts[k], done[k]) for phase, (counts, done) in self.counts.items()
               for k in sorted(counts)])
        self.info.update(warnings=self.notes, capture="partial" if self.notes else "ok")
        write(self.root / "run.json", json.dumps(self.info, indent=2) + "\n")
