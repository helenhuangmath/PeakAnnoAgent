"""Browser sign-in to the Claude API, so nobody has to find or copy an API key.

The sign-in itself is done by Anthropic's own command-line program, `ant` (`ant auth login`): it opens
the Claude Console in the browser and stores a login profile that the Anthropic SDK reads by itself.
This module finds that program, downloads it when it is missing (only when the user agrees), and runs
the sign-in either in the terminal (`peakanno-agent login`) or in the background for the web app.

PeakAnnoAgent never reads, copies or stores the tokens; it only checks that a profile exists."""

from __future__ import annotations

import hashlib
import io
import os
import platform
import re
import shutil
import socket
import subprocess
import sys
import tarfile
import threading
import time
import zipfile
from pathlib import Path
from typing import Callable, List, Optional

from .config import anthropic_credentials
from .engine.common import cache_dir

RELEASE_API = "https://api.github.com/repos/anthropics/anthropic-cli/releases/latest"
DOWNLOAD_PREFIX = "https://github.com/anthropics/anthropic-cli/releases/download/"
HELPER_SOURCE = "github.com/anthropics/anthropic-cli"
LOGIN_TIMEOUT = 330          # seconds; `ant` itself gives up after five minutes
URL_RE = re.compile(r"https://[^\s\"'<>]+")
NO_BROWSER_RE = re.compile(r"couldn'?t (launch|open) (a |the )?browser|no browser", re.I)


class SignInError(RuntimeError):
    pass


# ------------------------------------------------------------------ finding the helper

def helper_dir() -> Path:
    return cache_dir() / "bin"


def _exe() -> str:
    return "ant.exe" if os.name == "nt" else "ant"


_checked: dict = {}


def _is_anthropic_ant(path: str) -> bool:
    """Apache Ant, the Java build tool, has the same name. Tell the two apart by the version banner."""
    if path not in _checked:
        _checked[path] = _version_banner_ok(path)
    return _checked[path]


def _version_banner_ok(path: str) -> bool:
    try:
        out = subprocess.run([path, "--version"], capture_output=True, text=True, timeout=15,
                             stdin=subprocess.DEVNULL)
    except (OSError, subprocess.SubprocessError):
        return False
    return "apache" not in (out.stdout + out.stderr).lower()


def find_ant() -> Optional[str]:
    """The `ant` to use: PEAKANNOAGENT_ANT, then the copy this program downloaded, then PATH."""
    env = os.environ.get("PEAKANNOAGENT_ANT")
    if env:
        return env if Path(env).is_file() else None
    own = helper_dir() / _exe()
    if own.is_file():
        return str(own)
    found = shutil.which("ant")
    if found and _is_anthropic_ant(found):
        return found
    return None


# ------------------------------------------------------------------ downloading the helper

def asset_name(version: str, system: Optional[str] = None, machine: Optional[str] = None) -> str:
    """Release file for this computer, e.g. ant_2.16.0_macos_arm64.zip."""
    system = (system or sys.platform).lower()
    machine = (machine or platform.machine()).lower()
    if system.startswith("darwin"):
        os_name, ext = "macos", "zip"
    elif system.startswith("linux"):
        os_name, ext = "linux", "tar.gz"
    elif system.startswith(("win", "cygwin")):
        os_name, ext = "windows", "zip"
    else:
        raise SignInError(f"No sign-in helper is published for this system ({system}).")
    arch = {"x86_64": "amd64", "amd64": "amd64", "arm64": "arm64", "aarch64": "arm64"}.get(machine)
    if arch is None:
        raise SignInError(f"No sign-in helper is published for this processor ({machine}).")
    return f"ant_{version}_{os_name}_{arch}.{ext}"


def _binary_from_archive(name: str, data: bytes) -> bytes:
    """The `ant` program inside a release archive. Only that one file is read; nothing is unpacked
    to disk, so a path inside the archive can never write outside the helper folder."""
    wanted = {"ant", "ant.exe"}
    if name.endswith(".zip"):
        with zipfile.ZipFile(io.BytesIO(data)) as z:
            for member in z.namelist():
                if Path(member).name in wanted and not member.endswith("/"):
                    return z.read(member)
    else:
        with tarfile.open(fileobj=io.BytesIO(data), mode="r:gz") as t:
            for member in t.getmembers():
                if member.isfile() and Path(member.name).name in wanted:
                    return t.extractfile(member).read()
    raise SignInError(f"The downloaded file {name} does not contain the sign-in helper.")


def install_ant(log: Callable[[str], None] = lambda _msg: None) -> str:
    """Download Anthropic's `ant` for this computer into the PeakAnnoAgent cache, checking the
    SHA-256 published with the release. Returns the path of the program."""
    from .http import HttpError, _request, get_json
    try:
        release = get_json(RELEASE_API, timeout=30)
        version = str(release["tag_name"]).lstrip("v")
        name = asset_name(version)
        assets = {a["name"]: a["browser_download_url"] for a in release.get("assets", [])}
        sums_name = next((n for n in assets if n.endswith("checksums.txt")), None)
        if name not in assets or sums_name is None:
            raise SignInError(f"Release {version} of the sign-in helper has no file for this computer ({name}).")
        for url in (assets[name], assets[sums_name]):
            if not url.startswith(DOWNLOAD_PREFIX):
                raise SignInError("The sign-in helper would be downloaded from an unexpected address; stopped.")
        log(f"Downloading the sign-in helper ({name}) from {HELPER_SOURCE}")
        data = _request(assets[name], timeout=180)
        sums = _request(assets[sums_name], timeout=60).decode("utf-8", "replace")
    except HttpError as err:
        raise SignInError(f"Could not download the sign-in helper: {err}")
    except (KeyError, TypeError, ValueError) as err:
        raise SignInError(f"Unexpected answer from {HELPER_SOURCE}: {err}")
    expected = next((parts[0].lower() for parts in (line.split() for line in sums.splitlines())
                     if len(parts) >= 2 and parts[-1].lstrip("*") == name), None)
    if expected is None or hashlib.sha256(data).hexdigest() != expected:
        raise SignInError("The downloaded sign-in helper does not match its published checksum; nothing was installed.")
    binary = _binary_from_archive(name, data)
    dest = helper_dir() / _exe()
    dest.parent.mkdir(parents=True, exist_ok=True)
    tmp = dest.with_name(dest.name + ".part")
    tmp.write_bytes(binary)
    tmp.chmod(0o755)
    os.replace(tmp, dest)
    log(f"Sign-in helper {version} installed in {dest.parent}")
    return str(dest)


# ------------------------------------------------------------------ terminal sign-in

def login_in_terminal(ant: str, no_browser: bool = False) -> int:
    """Run the sign-in with the terminal attached, for `peakanno-agent login`."""
    cmd = [ant, "auth", "login"] + (["--no-browser"] if no_browser else [])
    try:
        return subprocess.call(cmd)
    except OSError as err:
        raise SignInError(f"Could not start the sign-in helper ({ant}): {err}")


# ------------------------------------------------------------------ background sign-in (web app)

def _free_port() -> int:
    with socket.socket(socket.AF_INET, socket.SOCK_STREAM) as s:
        s.bind(("127.0.0.1", 0))
        return s.getsockname()[1]


class SignIn:
    """One sign-in at a time, run in the background so a web page can follow it.

    States: idle, installing, waiting (the browser step is open), done, failed."""

    def __init__(self):
        self._lock = threading.Lock()
        self.state = "idle"
        self.message = ""
        self.url: Optional[str] = None
        self.browser_opened = True       # False when the page has to open the address itself
        self._proc: Optional[subprocess.Popen] = None
        self._lines: List[str] = []
        self._cancelled = False

    def status(self) -> dict:
        with self._lock:
            credentials = anthropic_credentials()
            return {"state": self.state, "message": self.message, "url": self.url,
                    "browser_opened": self.browser_opened,
                    "helper": bool(find_ant()), "helper_source": HELPER_SOURCE,
                    "signed_in": bool(credentials), "credentials": credentials}

    def _set(self, state: str, message: str = "") -> None:
        with self._lock:
            self.state, self.message = state, message

    def start(self, install: bool = False) -> dict:
        """Begin a sign-in. Without the helper, nothing happens unless `install` is true."""
        with self._lock:
            if self.state in ("installing", "waiting"):
                busy = True
            else:
                busy = False
                self.state, self.message, self.url, self.browser_opened = "installing", "", None, True
                self._lines, self._cancelled = [], False
        if not busy:
            if not find_ant() and not install:
                self._set("idle", "")
                return dict(self.status(), need_helper=True)
            threading.Thread(target=self._work, args=(install,), daemon=True).start()
        return self.status()

    def cancel(self) -> dict:
        with self._lock:
            self._cancelled = True
            proc = self._proc
        if proc is not None and proc.poll() is None:
            proc.terminate()
        self._set("idle", "")
        return self.status()

    # -- worker ------------------------------------------------------------
    def _work(self, install: bool) -> None:
        try:
            ant = find_ant()
            if ant is None:
                ant = install_ant(lambda msg: self._set("installing", msg))
            code, saw_no_browser = self._run([ant, "auth", "login"])
            if code != 0 and saw_no_browser and not self._cancelled:
                # no browser could be opened from here: print the address instead and let the page open it
                with self._lock:
                    self.url, self.browser_opened = None, False
                code, _ = self._run([ant, "auth", "login", "--no-browser", "--callback-port", str(_free_port())])
            if self._cancelled:
                return
            if code == 0 and anthropic_credentials():
                self._set("done", "Signed in.")
            else:
                tail = " ".join(line for line in self._lines[-4:] if line)
                self._set("failed", tail or "The sign-in did not finish.")
        except SignInError as err:
            self._set("failed", str(err))
        except Exception as err:  # the web server keeps running whatever happens here
            self._set("failed", f"{type(err).__name__}: {err}")

    def _run(self, cmd: List[str]) -> tuple:
        """Run one login command, follow its output for the address to open, wait for it to end."""
        try:
            # stdin is a pipe that stays open: the helper may also offer to read a pasted code, and an
            # immediate end-of-input would make it stop before the browser step is finished
            proc = subprocess.Popen(cmd, stdin=subprocess.PIPE, stdout=subprocess.PIPE,
                                    stderr=subprocess.STDOUT, text=True, errors="replace")
        except OSError as err:
            raise SignInError(f"Could not start the sign-in helper ({cmd[0]}): {err}")
        with self._lock:
            self._proc = proc
            self.state = "waiting"
            self.message = ("Finish the sign-in in the browser tab that opened." if self.browser_opened
                            else "Open the sign-in page and approve the request.")
        saw_no_browser = [False]

        def read():
            for line in proc.stdout:
                line = line.strip()
                if NO_BROWSER_RE.search(line):
                    saw_no_browser[0] = True
                found = URL_RE.search(line)
                with self._lock:
                    self._lines.append(line)
                    if found and self.url is None:
                        self.url = found.group(0).rstrip(".,)")

        reader = threading.Thread(target=read, daemon=True)
        reader.start()
        deadline = time.time() + LOGIN_TIMEOUT
        while proc.poll() is None and time.time() < deadline:
            time.sleep(0.2)
        if proc.poll() is None:
            proc.terminate()
            with self._lock:
                self._lines.append("Nobody approved the sign-in in time.")
        try:
            proc.wait(timeout=10)
        except subprocess.TimeoutExpired:
            proc.kill()
        reader.join(timeout=5)
        for stream in (proc.stdin, proc.stdout):
            try:
                stream.close()
            except OSError:
                pass
        with self._lock:
            self._proc = None
        return proc.returncode, saw_no_browser[0]
