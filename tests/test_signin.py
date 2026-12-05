"""Browser sign-in (`peakanno-agent login`, "Sign in with Claude" in the web app).

Anthropic's `ant` program is replaced by small shell scripts and its release download by in-memory
archives, so no test contacts the network, opens a browser or touches real credentials."""

import contextlib
import hashlib
import io
import os
import stat
import tarfile
import time
import unittest
import zipfile
from pathlib import Path
from unittest.mock import patch

from peakannoagent import signin
from peakannoagent.cli import main
from peakannoagent.config import SIGNIN_EXPIRED_HELP, anthropic_credentials, describe_api_error

from helpers import temp_dir
from test_regressions import CREDENTIAL_VARS

URL = "https://platform.claude.com/oauth/authorize?code=abc123"
# A stand-in `ant`. `auth login` prints the address, "signs in" by writing a profile, and exits 0.
SIGNS_IN = f"""#!/bin/sh
[ "$1" = "--version" ] && {{ echo "ant test stand-in"; exit 0; }}
echo "Opening {URL} in your browser."
mkdir -p "$ANTHROPIC_CONFIG_DIR/credentials"
echo '{{}}' > "$ANTHROPIC_CONFIG_DIR/credentials/default.json"
exit 0
"""
# Cannot open a browser unless asked not to; then it prints the address and signs in.
NEEDS_NO_BROWSER = f"""#!/bin/sh
case "$*" in
  *--no-browser*--callback-port*) echo "Open {URL}"
     mkdir -p "$ANTHROPIC_CONFIG_DIR/credentials"; echo '{{}}' > "$ANTHROPIC_CONFIG_DIR/credentials/default.json"; exit 0;;
  *) echo "couldn't launch browser automatically"; exit 1;;
esac
"""
REFUSES = "#!/bin/sh\necho 'timed out waiting for authorization'\nexit 1\n"
APACHE = "#!/bin/sh\necho 'Apache Ant(TM) version 1.10.14 compiled on August 16 2023'\n"


def script(tmp, name: str, text: str) -> str:
    path = Path(tmp) / name
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text)
    path.chmod(path.stat().st_mode | stat.S_IXUSR)
    return str(path)


@contextlib.contextmanager
def clean_env(tmp, **extra):
    """No credentials anywhere, and a private cache and config folder."""
    env = {k: v for k, v in os.environ.items() if k not in CREDENTIAL_VARS and k != "PEAKANNOAGENT_ANT"}
    env["ANTHROPIC_CONFIG_DIR"] = str(Path(tmp) / "anthropic_config")
    env["PEAKANNOAGENT_CACHE"] = str(Path(tmp) / "cache")
    env.update(extra)
    signin._checked.clear()
    with patch.dict(os.environ, env, clear=True):
        yield


def wait_for(sign_in: signin.SignIn, states, seconds: float = 20.0) -> dict:
    deadline = time.time() + seconds
    while time.time() < deadline:
        status = sign_in.status()
        if status["state"] in states:
            return status
        time.sleep(0.05)
    raise AssertionError(f"sign-in stayed in state {sign_in.status()['state']}")


def release(version: str, name: str, payload: bytes, good_checksum: bool = True, base: str = signin.DOWNLOAD_PREFIX):
    """A fake GitHub release: the JSON listing, and the bytes behind each download address."""
    if name.endswith(".zip"):
        buf = io.BytesIO()
        with zipfile.ZipFile(buf, "w") as z:
            z.writestr("ant", payload)
        archive = buf.getvalue()
    else:
        buf = io.BytesIO()
        with tarfile.open(fileobj=buf, mode="w:gz") as t:
            info = tarfile.TarInfo("../../ant")          # a hostile path: only the file name may be used
            info.size = len(payload)
            t.addfile(info, io.BytesIO(payload))
        archive = buf.getvalue()
    digest = hashlib.sha256(archive).hexdigest() if good_checksum else "0" * 64
    sums_name = f"ant_{version}_checksums.txt"
    files = {f"{base}v{version}/{name}": archive,
             f"{base}v{version}/{sums_name}": f"{digest}  {name}\n{'1' * 64}  other.zip\n".encode()}
    listing = {"tag_name": f"v{version}", "assets": [{"name": n.rsplit("/", 1)[-1], "browser_download_url": n}
                                                      for n in files]}
    return listing, files


class HelperTest(unittest.TestCase):
    def test_release_file_names(self):
        self.assertEqual(signin.asset_name("2.16.0", "darwin", "arm64"), "ant_2.16.0_macos_arm64.zip")
        self.assertEqual(signin.asset_name("2.16.0", "darwin", "x86_64"), "ant_2.16.0_macos_amd64.zip")
        self.assertEqual(signin.asset_name("2.16.0", "linux", "aarch64"), "ant_2.16.0_linux_arm64.tar.gz")
        self.assertEqual(signin.asset_name("2.16.0", "win32", "AMD64"), "ant_2.16.0_windows_amd64.zip")
        with self.assertRaises(signin.SignInError):
            signin.asset_name("2.16.0", "sunos", "x86_64")
        with self.assertRaises(signin.SignInError):
            signin.asset_name("2.16.0", "linux", "riscv64")

    def install(self, tmp, **kw):
        name = signin.asset_name("9.9.9")
        listing, files = release("9.9.9", name, SIGNS_IN.encode(), **kw)
        with clean_env(tmp), patch("peakannoagent.http.get_json", return_value=listing), \
                patch("peakannoagent.http._request", side_effect=lambda url, **_kw: files[url]):
            try:
                return signin.install_ant(), signin.find_ant()
            finally:
                self.installed = (Path(tmp) / "cache" / "bin" / signin._exe()).is_file()

    def test_download_is_checked_and_installed_in_the_cache(self):
        tmp = temp_dir(self)
        path, found = self.install(tmp)
        self.assertEqual(Path(path), Path(tmp) / "cache" / "bin" / signin._exe())
        self.assertEqual(path, found)
        self.assertTrue(os.access(path, os.X_OK))
        self.assertEqual(Path(path).read_text(), SIGNS_IN)
        self.assertFalse((Path(tmp) / "ant").exists())            # the hostile archive path was not followed

    def test_wrong_checksum_installs_nothing(self):
        tmp = temp_dir(self)
        with self.assertRaisesRegex(signin.SignInError, "checksum"):
            self.install(tmp, good_checksum=False)
        self.assertFalse(self.installed)

    def test_unexpected_download_address_is_refused(self):
        tmp = temp_dir(self)
        with self.assertRaisesRegex(signin.SignInError, "unexpected address"):
            self.install(tmp, base="https://example.org/releases/")
        self.assertFalse(self.installed)

    @unittest.skipIf(os.name == "nt", "shell stand-ins")
    def test_apache_ant_on_the_path_is_not_used(self):
        tmp = temp_dir(self)
        script(tmp, "bin/ant", APACHE)
        with clean_env(tmp, PATH=f"{Path(tmp) / 'bin'}{os.pathsep}{os.environ.get('PATH', '')}"):
            self.assertIsNone(signin.find_ant())
        script(tmp, "bin/ant", SIGNS_IN)
        with clean_env(tmp, PATH=f"{Path(tmp) / 'bin'}{os.pathsep}{os.environ.get('PATH', '')}"):
            self.assertEqual(signin.find_ant(), str(Path(tmp) / "bin" / "ant"))

    def test_refused_credentials_are_explained(self):
        class AuthenticationError(Exception):
            pass
        self.assertIn(SIGNIN_EXPIRED_HELP, describe_api_error(AuthenticationError("401")))
        self.assertEqual(describe_api_error(ValueError("x")), "ValueError: x")


@unittest.skipIf(os.name == "nt", "shell stand-ins")
class BackgroundSignInTest(unittest.TestCase):
    def test_sign_in_finishes_and_reports_the_address(self):
        tmp = temp_dir(self)
        with clean_env(tmp, PEAKANNOAGENT_ANT=script(tmp, "ant", SIGNS_IN)):
            sign_in = signin.SignIn()
            self.assertFalse(sign_in.status()["signed_in"])
            sign_in.start()
            status = wait_for(sign_in, ("done", "failed"))
            self.assertEqual(status["state"], "done", status)
            self.assertEqual(status["url"], URL)
            self.assertTrue(status["browser_opened"])
            self.assertTrue(status["signed_in"])
            self.assertEqual(anthropic_credentials(), "sign-in profile (ant auth login)")

    def test_no_browser_falls_back_to_an_address_the_page_opens(self):
        tmp = temp_dir(self)
        with clean_env(tmp, PEAKANNOAGENT_ANT=script(tmp, "ant", NEEDS_NO_BROWSER)):
            sign_in = signin.SignIn()
            sign_in.start()
            status = wait_for(sign_in, ("done", "failed"))
            self.assertEqual(status["state"], "done", status)
            self.assertEqual(status["url"], URL)
            self.assertFalse(status["browser_opened"])

    def test_failure_keeps_the_helper_message_and_can_be_retried(self):
        tmp = temp_dir(self)
        with clean_env(tmp, PEAKANNOAGENT_ANT=script(tmp, "ant", REFUSES)):
            sign_in = signin.SignIn()
            sign_in.start()
            status = wait_for(sign_in, ("done", "failed"))
            self.assertEqual(status["state"], "failed")
            self.assertIn("timed out waiting for authorization", status["message"])
            self.assertFalse(status["signed_in"])
            script(tmp, "ant", SIGNS_IN)
            sign_in.start()
            self.assertEqual(wait_for(sign_in, ("done", "failed"))["state"], "done")

    def test_nothing_is_downloaded_without_consent(self):
        tmp = temp_dir(self)
        with clean_env(tmp, PATH=str(Path(tmp) / "empty")), \
                patch("peakannoagent.signin.install_ant", side_effect=AssertionError("downloaded")):
            sign_in = signin.SignIn()
            status = sign_in.start(install=False)
            self.assertTrue(status["need_helper"])
            self.assertEqual(status["state"], "idle")
            self.assertFalse(status["helper"])

    def test_consent_downloads_then_signs_in(self):
        tmp = temp_dir(self)
        helper = script(tmp, "downloaded/ant", SIGNS_IN)
        with clean_env(tmp), patch("peakannoagent.signin.find_ant", return_value=None), \
                patch("peakannoagent.signin.install_ant", side_effect=lambda log: (log("Downloading"), helper)[1]):
            sign_in = signin.SignIn()
            sign_in.start(install=True)
            self.assertEqual(wait_for(sign_in, ("done", "failed"))["state"], "done")


@unittest.skipIf(os.name == "nt", "shell stand-ins")
class CommandLineTest(unittest.TestCase):
    def test_login_command_signs_in(self):
        tmp = temp_dir(self)
        err = io.StringIO()
        with clean_env(tmp, PEAKANNOAGENT_ANT=script(tmp, "ant", SIGNS_IN)), contextlib.redirect_stderr(err):
            self.assertEqual(main(["login"]), 0)
        self.assertIn("Signed in", err.getvalue())

    def test_login_without_helper_and_without_a_terminal_downloads_nothing(self):
        tmp = temp_dir(self)
        err = io.StringIO()
        with clean_env(tmp, PATH=str(Path(tmp) / "empty")), contextlib.redirect_stderr(err), \
                patch("sys.stdin", io.StringIO("")), \
                patch("peakannoagent.signin.install_ant", side_effect=AssertionError("downloaded")):
            self.assertEqual(main(["login"]), 2)
        self.assertIn("login --yes", err.getvalue())

    def test_failed_login_is_reported(self):
        tmp = temp_dir(self)
        err = io.StringIO()
        with clean_env(tmp, PEAKANNOAGENT_ANT=script(tmp, "ant", REFUSES)), contextlib.redirect_stderr(err):
            self.assertEqual(main(["login"]), 1)
        self.assertIn("did not finish", err.getvalue())


class WebSignInTest(unittest.TestCase):
    def setUp(self):
        try:
            from peakannoagent.web import create_app
        except ImportError:
            self.skipTest("Flask not installed")
        self.tmp = temp_dir(self)
        self.app = create_app(str(Path(self.tmp) / "runs"))
        self.c = self.app.test_client()

    def test_status_and_pages_offer_the_button_when_not_signed_in(self):
        with clean_env(self.tmp, PATH=str(Path(self.tmp) / "empty")):
            status = self.c.get("/api/signin").get_json()
            self.assertEqual((status["state"], status["signed_in"], status["helper"]), ("idle", False, False))
            try:
                import anthropic  # noqa: F401
            except ImportError:
                return
            page = self.c.get("/").data
            self.assertIn(b"data-signin", page)
            self.assertIn(b"signin.js", page)
        with clean_env(self.tmp, ANTHROPIC_API_KEY="sk-test"):
            self.assertNotIn(b'class="signin"', self.c.get("/").data)
            self.assertTrue(self.c.get("/api/signin").get_json()["signed_in"])

    def test_only_a_browser_on_this_machine_may_use_it(self):
        with clean_env(self.tmp, PATH=str(Path(self.tmp) / "empty")), \
                patch.object(self.app.signin, "start", side_effect=AssertionError("started")):
            docker = self.c.get("/api/signin", environ_base={"REMOTE_ADDR": "172.17.0.1"})
            self.assertEqual(docker.status_code, 403)
            self.assertIn("ANTHROPIC_API_KEY", docker.get_json()["error"])
            self.assertEqual(self.c.get("/api/signin", headers={"Host": "evil.example:8766"}).status_code, 403)
            # a form post from another site carries no JSON body; a scripted one carries its Origin
            self.assertEqual(self.c.post("/api/signin", data={"install": "1"}).status_code, 403)
            self.assertEqual(self.c.post("/api/signin", json={"install": True},
                                         headers={"Origin": "https://evil.example"}).status_code, 403)
            self.assertEqual(self.c.delete("/api/signin").status_code, 403)

    @unittest.skipIf(os.name == "nt", "shell stand-ins")
    def test_button_flow_through_the_api(self):
        with clean_env(self.tmp, PATH=str(Path(self.tmp) / "empty")):
            first = self.c.post("/api/signin", json={"install": False}, headers={"Origin": "http://localhost"})
            self.assertEqual(first.status_code, 200)
            self.assertTrue(first.get_json()["need_helper"])
        with clean_env(self.tmp, PEAKANNOAGENT_ANT=script(self.tmp, "ant", SIGNS_IN)):
            self.assertEqual(self.c.post("/api/signin", json={}).status_code, 200)
            status = wait_for(self.app.signin, ("done", "failed"))
            self.assertEqual(status["state"], "done", status)
            self.assertTrue(self.c.get("/api/signin").get_json()["signed_in"])


if __name__ == "__main__":
    unittest.main()
