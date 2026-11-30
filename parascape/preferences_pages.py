"""The Preferences pages that are not the map's own controls.

`Window.build_preferences` builds the controls it has always owned -- theme, colour map, points,
lighting, background blobs, window size, GPU, logging -- and these functions add every other
setting ParaScape reads, each on its category's page, each registered with the window's
:class:`~parascape.preferences_window.PreferencesWindow` so Cancel can undo it and Restore
defaults can reset it.

Every control here writes a key something already reads (Einar asked for all the settings,
2026-11-30, and a control that nothing reads is worse than none). The two exceptions are
labelled as what they are: the data folders and the hosts are shown, not set, because they are
chosen by environment variables before the window exists; a change here could not take effect.
"""
from __future__ import annotations

import os

from PySide6 import QtCore, QtWidgets

from . import theme as TH

_STORE = ("parascape", "parascape")


def _settings():
    """The window's store: `data/species`, `navigator/ai_provider`, `display/*`, `compute/*`."""
    return QtCore.QSettings(*_STORE)


def _shell_settings():
    """The module shell's store (`ambient/*`, `landing/*`, `prefs/*`, `relay/*`). A second file,
    named ParaScape/ParaScape; each key is written where its reader reads it."""
    from .backdrops import _compat as AC
    return AC._settings()


def _path_row(path: str, env: str, why: str) -> QtWidgets.QWidget:
    """A folder, read-only, with a button that opens it."""
    from .preferences_window import open_folder
    row = QtWidgets.QWidget()
    lay = QtWidgets.QHBoxLayout(row)
    lay.setContentsMargins(0, 0, 0, 0)
    label = QtWidgets.QLabel(path)
    label.setWordWrap(True)
    label.setTextInteractionFlags(QtCore.Qt.TextInteractionFlag.TextSelectableByMouse)
    lay.addWidget(label, 1)
    button = QtWidgets.QPushButton("Open")
    button.setToolTip(f"Open this folder in the file manager. {why}")
    button.clicked.connect(lambda: open_folder(path))
    lay.addWidget(button)
    label.setToolTip(f"{why} Set by the environment variable {env} before ParaScape starts; "
                     f"it cannot change while the program is running.")
    return row


# ---------------------------------------------------------------------- General
def build_general(window, dlg, form) -> None:
    """The organism opened at start, and whether Home starts on the Navigator."""
    from . import app as A
    offered = A.available_species() or [A.DEFAULT_SPECIES]
    window.pref_species = QtWidgets.QComboBox()
    window.pref_species.addItems(list(offered))
    stored = str(_settings().value("data/species", A.DEFAULT_SPECIES) or A.DEFAULT_SPECIES)
    window.pref_species.setCurrentText(stored if stored in offered else offered[0])
    window.pref_species.setToolTip(
        "The organism whose map opens when ParaScape starts. It takes effect at the next start; "
        "switching organism now, from the File menu, opens a new window and also changes this.")
    window.pref_species.currentTextChanged.connect(
        lambda name: _settings().setValue("data/species", name))
    form.addRow("organism at start", window.pref_species)
    dlg.bind(window.pref_species, A.DEFAULT_SPECIES if A.DEFAULT_SPECIES in offered
             else offered[0], "General")

    from .backdrops import _compat as AC
    on = AC._as_bool(_shell_settings().value("landing/navigator", True), True)
    window.pref_navigator = TH.Switch("", checked=on)
    window.pref_navigator.setToolTip(
        "Show the Navigator -- one field for a gene, a question, a module or a dataset -- as the "
        "first page of Home. Off, Home is the module tiles alone. The same switch as Help ▸ "
        "Navigator.")

    def set_navigator(value):
        value = bool(value)
        _shell_settings().setValue("landing/navigator", value)
        land = getattr(window, "landing", None)
        if land is not None:
            switch = getattr(land, "_switch", None)
            for button in (switch.buttons() if switch is not None else ()):
                button.setVisible(value)
            if not value and getattr(land, "page", "") == "Navigator":
                land.show_page("Modules")
        action = getattr(window, "landing_navigator_action", None)
        if action is not None and action.isChecked() != value:
            action.blockSignals(True)
            action.setChecked(value)
            action.blockSignals(False)
    window.pref_navigator.toggled.connect(set_navigator)
    form.addRow("Navigator on Home", window.pref_navigator)
    dlg.bind(window.pref_navigator, True, "General")


# ---------------------------------------------------------------------- Appearance
def build_appearance_extra(window, dlg, form) -> None:
    """How solid the module containers are over the animated field (View ▸ Container opacity)."""
    from .backdrops import _compat as AC
    from . import landing_install as LI
    window.pref_pane_opacity = QtWidgets.QComboBox()
    for pct in LI.OPACITY_CHOICES:
        window.pref_pane_opacity.addItem(f"{pct} %", pct)
    current = int(round(AC.get_pane_opacity() * 100))
    i = window.pref_pane_opacity.findData(current)
    if i < 0:
        window.pref_pane_opacity.addItem(f"{current} %", current)
        i = window.pref_pane_opacity.count() - 1
    window.pref_pane_opacity.setCurrentIndex(i)
    window.pref_pane_opacity.setToolTip(
        "How solid the containers in every module are. Lower lets more of the animated "
        "background show through, as in spaCR. The same choice as View ▸ Container opacity.")

    def choose(_i):
        pct = window.pref_pane_opacity.currentData()
        AC.set_pane_opacity(pct / 100)
        try:
            from .shell import ModuleShell
            for shell in window.findChildren(ModuleShell):
                shell.refresh_style()
        except Exception:
            pass
        menu = getattr(window, "landing_opacity_menu", None)
        if menu is not None:
            for action in menu.actions():
                action.setChecked(action.text() == f"{pct} %")
    window.pref_pane_opacity.currentIndexChanged.connect(choose)
    form.addRow("module container opacity", window.pref_pane_opacity)
    dlg.bind(window.pref_pane_opacity, AC.DEFAULT_PANE_OPACITY_PCT, "Appearance")


# ---------------------------------------------------------------------- Background
def _restart_animation(window) -> None:
    """Rebuild the animated field so a setting read when it starts takes effect now."""
    from .backdrops import _compat as AC
    land = getattr(window, "landing", None)
    if land is not None and AC.get_ambient_enabled():
        land.set_theme(AC.get_ambient_theme())


def _bool_key(window, dlg, form, label, key, default, tip, restart=False, after=None,
              page="Background"):
    from .backdrops import _compat as AC
    switch = TH.Switch("", checked=AC._as_bool(_shell_settings().value(key, default), default))
    switch.setToolTip(tip)

    def write(on):
        _shell_settings().setValue(key, bool(on))
        if after is not None:
            after()
        if restart:
            _restart_animation(window)
    switch.toggled.connect(write)
    form.addRow(label, switch)
    dlg.bind(switch, default, page)
    return switch


def build_background_extra(window, dlg, form) -> None:
    """spaCR's animated field behind Home and the modules (View ▸ Animation), and its manners."""
    from .backdrops import _compat as AC
    from .backdrops import engines as AE
    window.pref_animation = QtWidgets.QComboBox()
    for theme in AE.ANIMATION_CHOICES:
        try:
            label = AE.animation_label(theme)
        except Exception:
            label = theme
        window.pref_animation.addItem(label, theme)
    current = AC.get_ambient_theme() if AC.get_ambient_enabled() else AE.NO_ANIMATION
    window.pref_animation.setCurrentIndex(max(0, window.pref_animation.findData(current)))
    window.pref_animation.setToolTip(
        "The animated backdrop behind the Navigator, the module tiles and every module, from "
        "spaCR. 'none' draws nothing and runs no timer. The same choice as View ▸ Animation.")

    def choose(_i):
        theme = window.pref_animation.currentData()
        land = getattr(window, "landing", None)
        if land is not None:
            land.set_theme(theme)
        else:
            _shell_settings().setValue("ambient/theme", theme)
        menu = getattr(window, "landing_animation_menu", None)
        if menu is not None:
            for action in menu.actions():
                action.setChecked(action.text() == window.pref_animation.currentText())
    window.pref_animation.currentIndexChanged.connect(choose)
    form.addRow("animation", window.pref_animation)
    dlg.bind(window.pref_animation, AE.DEFAULT_THEME, "Background")

    window.pref_reduce_motion = _bool_key(
        window, dlg, form, "reduce motion", "ambient/reduce_motion", False,
        "Hold the animated field and the AI symbol still. Off by default, as in spaCR.",
        restart=True)
    window.pref_dynamic = _bool_key(
        window, dlg, form, "pause while working", "ambient/dynamic", True,
        "Let a running analysis pause the animation, so the computer spends its time on the "
        "analysis. On by default, as in spaCR.", restart=True)
    window.pref_click_ripples = _bool_key(
        window, dlg, form, "click ripples", "ambient/click_ripples", True,
        "A ripple in the animated field where you click. Scenery only; it never takes a click.",
        restart=True)

    def refade():
        try:
            from .backdrops import field_fade
            field_fade.invalidate_field_fade()
        except Exception:
            pass
    window.pref_field_fade = _bool_key(
        window, dlg, form, "field fade", "ambient/field_fade", True,
        "Text fields fade into the animated field at their edges, as in spaCR. Off gives every "
        "field a plain solid edge.", after=refade)


# ---------------------------------------------------------------------- Performance
def build_performance_extra(window, dlg, form) -> None:
    """Where the animated field is drawn: on the CPU, on the GPU, or whichever works."""
    from .backdrops import _compat as AC
    window.pref_graphics = QtWidgets.QComboBox()
    for key, label in (("auto", "auto (GPU when it works)"), ("gpu", "GPU"), ("cpu", "CPU")):
        window.pref_graphics.addItem(label, key)
    window.pref_graphics.setCurrentIndex(
        max(0, window.pref_graphics.findData(AC._flow_graphics_backend())))
    window.pref_graphics.setToolTip(
        "Where the animated background is drawn. auto asks for the GPU and falls back to the CPU "
        "where moderngl or a GPU context is missing; CPU never touches the GPU. This is the "
        "animation only -- the GPU switch above is for searches and maps.")

    def choose(_i):
        _shell_settings().setValue("ambient/graphics_backend", window.pref_graphics.currentData())
        _restart_animation(window)
    window.pref_graphics.currentIndexChanged.connect(choose)
    form.addRow("animation drawn on", window.pref_graphics)
    dlg.bind(window.pref_graphics, "auto", "Performance")
    cpus = QtWidgets.QLabel(f"{os.cpu_count()} CPUs on this computer. Searches use them all; "
                            "the Jobs panel shows memory and can free it.")
    cpus.setWordWrap(True)
    form.addRow("processors", cpus)


# ---------------------------------------------------------------------- Data
def build_data(window, dlg, form) -> None:
    """Where the data is read from, where downloads go, and where they come from. Shown, not
    set: all three are fixed before the window exists."""
    from . import paths
    from . import data_manager as DM
    form.addRow("data in use", _path_row(
        paths.data_dir(), paths.ENV_CACHE,
        "The built map and evidence tables this window was opened from."))
    form.addRow("downloads go to", _path_row(
        paths.download_dir(), paths.ENV_CACHE,
        "Where a data release for this version is unpacked when it is downloaded."))
    form.addRow("your own files", _path_row(
        paths.user_cache_dir(), paths.ENV_STATE,
        "Kept runs, annotations, logs and downloads: the things that are yours, not the data's."))
    hosts = QtWidgets.QLabel(
        "Hugging Face (dataset einarolafsson/parascape-data) first, then GitHub releases. "
        "Each file is checked against its published SHA-256 before it is used.")
    hosts.setWordWrap(True)
    hosts.setToolTip(f"{DM.HOST}\n{DM.GITHUB_RELEASES}")
    form.addRow("downloaded from", hosts)
    try:
        from . import fetch_names
        key = "set" if fetch_names.api_key() else "not set"
        api = QtWidgets.QLabel(f"VEuPathDB key {key} ({fetch_names.API_KEY_ENV})")
        api.setToolTip("Only the rebuild of gene names from VEuPathDB uses it. Read from the "
                       "environment and never written to disk by ParaScape.")
        form.addRow("VEuPathDB", api)
    except Exception:
        pass


# ---------------------------------------------------------------------- AI
def _provider_status(provider) -> str:
    if provider is None:
        return ("No assistant chosen yet: the first click on the AI symbol in the Navigator "
                "asks which one should answer.")
    if provider.hosted:
        return ("Ready. The free ParaScape AI answers through the ParaScape relay, within a "
                "daily allowance. No account, nothing to install, no key.")
    if provider.available():
        return (f"Ready: `{provider.cli}` is installed. It answers with the account it is signed "
                f"in to; if it is not, run `{provider.login_command}` in a terminal.")
    return (f"Not installed on this computer. Install it with `{provider.install_hint}`, then "
            f"sign in with `{provider.login_command}`. Until then the free ParaScape AI answers.")


def apply_provider(window, name: str) -> None:
    """Make `name` the assistant everywhere ParaScape asks one: the Navigator's AI symbol and the
    assistant panel. An empty name means none chosen yet."""
    s = _settings()
    if name:
        s.setValue("navigator/ai_provider", name)
    else:
        s.remove("navigator/ai_provider")
    try:
        from .navigator import NavigatorPage
        pages = window.findChildren(NavigatorPage)
    except Exception:
        pages = []
    for page in pages:
        if getattr(page, "_ai_provider", None) == name:
            continue
        try:
            page._cancel_ai()
        except Exception:
            pass
        page._ai_provider = name
        page.ai_button.set_provider(name or "parascape")
        if not name and page.ai_button.isChecked():
            page.ai_button.setChecked(False)
        page._update_ai_tooltip()
    chat = getattr(window, "chat", None)
    if chat is not None and name:
        i = chat.provider_box.findData(name)
        if i >= 0:
            chat.provider_box.setCurrentIndex(i)


def build_ai(window, dlg, form) -> None:
    """spaCR's AI settings: which assistant answers, what it needs, and how it is reached."""
    from . import chat, relay
    window.pref_ai_provider = QtWidgets.QComboBox()
    window.pref_ai_provider.addItem("ask on first use", "")
    for p in chat.PROVIDERS:
        window.pref_ai_provider.addItem(p.label if p.available() else f"{p.label} — not installed",
                                        p.name)
    saved = str(_settings().value("navigator/ai_provider", "") or "")
    window.pref_ai_provider.setCurrentIndex(max(0, window.pref_ai_provider.findData(saved)))
    window.pref_ai_provider.setToolTip(
        "Which assistant answers, in the Navigator (the ring-and-dot symbol at the end of the "
        "field) and in the assistant panel (Tools). The same four as spaCR: the free ParaScape "
        "AI, which needs no account, and Claude, ChatGPT and Gemini through their own "
        "command-line tools and your own sign-in. A change takes effect at once. Right-clicking "
        "the AI symbol chooses the same thing.")
    window.pref_ai_status = QtWidgets.QLabel("")
    window.pref_ai_status.setWordWrap(True)
    window.pref_ai_status.setObjectName("PreferencesAiStatus")

    def show_status():
        name = window.pref_ai_provider.currentData()
        window.pref_ai_status.setText(_provider_status(
            next((p for p in chat.PROVIDERS if p.name == name), None)))

    def choose(_i):
        apply_provider(window, window.pref_ai_provider.currentData() or "")
        show_status()
    window.pref_ai_provider.currentIndexChanged.connect(choose)
    show_status()
    form.addRow("assistant", window.pref_ai_provider)
    form.addRow("", window.pref_ai_status)
    dlg.bind(window.pref_ai_provider, "", "AI")

    recheck = QtWidgets.QPushButton("check installed assistants again")
    recheck.setToolTip("Look for the claude, codex and gemini commands again, after installing "
                       "one, without restarting ParaScape.")

    def again():
        for i, p in enumerate(chat.PROVIDERS, start=1):
            window.pref_ai_provider.setItemText(
                i, p.label if p.available() else f"{p.label} — not installed")
        show_status()
        if getattr(window, "chat", None) is not None:
            current = window.chat.provider_box.currentData()
            window.chat.refresh_providers()
            i = window.chat.provider_box.findData(current)
            if i >= 0:
                window.chat.provider_box.setCurrentIndex(i)
    recheck.clicked.connect(again)
    form.addRow("", recheck)

    keys = QtWidgets.QLabel(
        "None are stored. ParaScape never asks for an API key: Claude, ChatGPT and Gemini answer "
        "through their own command-line tools with the account you signed in to there "
        "(`claude setup-token`, `codex login`, `gemini auth login`), and the free ParaScape AI "
        "needs no account. There is nothing here to leak or forget to revoke.")
    keys.setWordWrap(True)
    keys.setToolTip("Why there is no key field: a subscription sign-in held by the vendor's own "
                    "tool is safer than a key kept in ParaScape's settings file.")
    form.addRow("API keys", keys)

    endpoint = QtWidgets.QLabel(relay.relay_url())
    endpoint.setTextInteractionFlags(QtCore.Qt.TextInteractionFlag.TextSelectableByMouse)
    endpoint.setToolTip(
        f"Where the free ParaScape AI and the error reports go: ParaScape's own relay. Set "
        f"{relay.RELAY_ENV} to an https:// address (or http://localhost for a local relay) "
        f"before starting ParaScape to use another; it cannot change while it runs.")
    form.addRow("free AI endpoint", endpoint)
    model = QtWidgets.QLabel("Each assistant answers with the model its own tool is set to; "
                             "the free ParaScape AI uses the relay's model.")
    model.setWordWrap(True)
    model.setToolTip("ParaScape passes a question and a description of the map to the tool and "
                     "does not choose the model, as in spaCR.")
    form.addRow("model", model)
    timeout = QtWidgets.QLabel("An answer that has not arrived after 3 minutes is stopped; "
                               "turning the AI symbol off stops it at once.")
    timeout.setWordWrap(True)
    form.addRow("time limit", timeout)


# ---------------------------------------------------------------------- Privacy
def build_privacy(window, dlg, form) -> None:
    """What ParaScape may send: error reports, through the relay, and nothing else."""
    from . import relay
    window.pref_error_reports = QtWidgets.QComboBox()
    for key, label in (("ask", "ask each time"), ("always", "send without asking"),
                       ("never", "never send")):
        window.pref_error_reports.addItem(label, key)
    window.pref_error_reports.setCurrentIndex(
        max(0, window.pref_error_reports.findData(relay.consent())))
    window.pref_error_reports.setToolTip(
        "When ParaScape meets an error it did not expect, it can file an anonymised report as an "
        "issue on EinarOlafsson/parascape through ParaScape's relay, with no GitHub account. A "
        "report holds the error, file and function names (never paths), and the ParaScape, "
        "Python, Qt and operating-system versions. Never your data, file names, paths, logs or "
        "settings. 'ask each time' shows the report before anything is sent.")
    window.pref_error_reports.currentIndexChanged.connect(
        lambda _i: relay.set_consent(window.pref_error_reports.currentData()))
    form.addRow("error reports", window.pref_error_reports)
    dlg.bind(window.pref_error_reports, "ask", "Privacy")
    net = QtWidgets.QLabel(
        "ParaScape goes online only to download data you ask for, to look up names you ask it "
        "to, to ask the AI you chose, and to send an error report you allowed.")
    net.setWordWrap(True)
    form.addRow("network", net)


# ---------------------------------------------------------------------- the window's own controls
def _gpu_default() -> bool:
    """What the GPU switch shows on a fresh install: on where a backend is there (`_gpu_wanted`)."""
    try:
        from . import gpu
        return any(gpu.available()[k] for k in ("cuml", "cupy", "torch"))
    except Exception:
        return False


def bind_window_controls(window, dlg) -> None:
    """Register the controls `build_preferences` made, with the values a fresh install has."""
    from . import ambient, lighting
    from . import app as A
    defaults = [
        ("theme_box", "dark", "Appearance"),
        ("cmap_box", "auto (match the data)", "Appearance"),
        ("point_box", TH.DEFAULT_POINT_STYLE, "Appearance"),
        ("mode_box", "occlude", "Appearance"),
        ("zoom_box", 100, "Appearance"),
        ("container_opacity", 1.0, "Appearance"),
        ("spin_speed", 0.35, "Map"),
        ("depth_box", True, "Map"),
        ("ground_box", True, "Map"),
        ("light_box", lighting.DEFAULT_MODE, "Map"),
        ("light_source", lighting.DEFAULT_SOURCE, "Map"),
        ("pointer_mode", lighting.DEFAULT_POINTER_MODE, "Map"),
        ("light_response", lighting.DEFAULT_RESPONSE, "Map"),
        ("target_marker", lighting.DEFAULT_TARGET_MARKER, "Map"),
        ("light_mood", lighting.DEFAULT_MOOD, "Map"),
        ("point_render", lighting.DEFAULT_POINT_MODE, "Map"),
        ("ambient_box", "none", "Background"),
        ("ambient_speed", ambient.DEFAULT_SPEED, "Background"),
        ("ambient_size", ambient.DEFAULT_SIZE, "Background"),
        ("ambient_density", ambient.DEFAULT_DENSITY, "Background"),
        ("window_size_box", A.MATCH_SCREEN, "Window"),
        ("fullscreen_switch", False, "Window"),
        ("gpu_switch", _gpu_default(), "Performance"),
        ("log_box", False, "Logging"),
        ("log_file_level", "DEBUG", "Logging"),
        ("log_console_level", "WARNING", "Logging"),
    ]
    for attr, default, page in defaults:
        widget = getattr(window, attr, None)
        if widget is not None:
            dlg.bind(widget, default, page)
