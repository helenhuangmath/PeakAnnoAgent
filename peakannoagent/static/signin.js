/* "Sign in with Claude": starts the browser sign-in on this computer and follows it.
   Every element with data-signin becomes a sign-in box; all boxes on a page show the same state. */
(function () {
  const boxes = Array.from(document.querySelectorAll("[data-signin]"));
  if (!boxes.length) return;
  const JSON_HEADERS = {"Content-Type": "application/json"};
  const HINT = "Opens the Claude Console in your browser. No API key to copy.";
  let timer = null;

  function el(tag, text, cls) {
    const e = document.createElement(tag);
    if (text) e.textContent = text;
    if (cls) e.className = cls;
    return e;
  }
  function button(label, onClick, cls) {
    const b = el("button", label, "btn small " + (cls || ""));
    b.type = "button";
    b.addEventListener("click", onClick);
    return b;
  }

  async function call(method, body) {
    const opts = {method: method, headers: JSON_HEADERS};
    if (body) opts.body = JSON.stringify(body);
    try {
      const r = await fetch("/api/signin", opts);
      return await r.json();
    } catch (err) {
      return {error: "The PeakAnnoAgent server did not answer."};
    }
  }

  function signedIn(s) {
    // agent mode and the chat are usable now, without reloading (a filled-in form stays as it is)
    document.querySelectorAll('input[type="hidden"][name="mode"]').forEach((i) => { i.value = "agent"; });
    document.querySelectorAll("[data-signin-hide]").forEach((e) => e.remove());
    boxes.forEach((box) => {
      box.replaceChildren(el("span", "Signed in to the Claude API" + (s.credentials ? " (" + s.credentials + ")." : "."), "signin-ok"));
    });
  }

  function render(s) {
    if (timer) { clearTimeout(timer); timer = null; }
    if (s.signed_in || s.state === "done") return signedIn(s);
    boxes.forEach((box) => {
      const parts = [];
      if (s.error) {
        parts.push(el("span", s.error, "signin-msg"));
      } else if (s.state === "installing") {
        parts.push(el("span", s.message || "Preparing the sign-in…", "signin-msg"));
      } else if (s.state === "waiting") {
        parts.push(el("span", s.message, "signin-msg"));
        if (s.url && s.url.indexOf("https://") === 0) {
          const a = el("a", s.browser_opened ? "No tab opened? Open the sign-in page" : "Open the sign-in page",
                       s.browser_opened ? "" : "btn small primary");
          a.href = s.url; a.target = "_blank"; a.rel = "noopener";
          parts.push(a);
        }
        parts.push(button("Cancel", async () => render(await call("DELETE", {})), "ghost"));
      } else if (s.need_helper) {
        parts.push(el("span", "The sign-in uses Anthropic's sign-in program (ant), which is not on this computer yet. " +
                              "Download it (about 15 MB, from " + s.helper_source + ")?", "signin-msg"));
        parts.push(button("Download and sign in", () => start(true), "primary"));
      } else {
        if (s.state === "failed") parts.push(el("span", "The sign-in did not work: " + s.message, "signin-msg signin-err"));
        parts.push(button(s.state === "failed" ? "Try again" : "Sign in with Claude", () => start(false), "primary"));
        if (s.state !== "failed") parts.push(el("span", HINT, "signin-msg"));
      }
      box.replaceChildren(...parts);
    });
    if (s.state === "installing" || s.state === "waiting") timer = setTimeout(refresh, 1500);
  }

  async function refresh() { render(await call("GET")); }
  async function start(install) { render(await call("POST", {install: install})); }

  refresh();
})();
