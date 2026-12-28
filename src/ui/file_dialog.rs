//! Cross-platform native file dialog helpers with macOS Finder paste navigation.
//!
//! On macOS, `winit` creates a minimal `NSApp.mainMenu` containing only the application
//! menu and no `Edit` menu. Without standard `Edit` menu items (`Cut`, `Copy`, `Paste`,
//! `Select All`, `Undo`, `Redo`), AppKit cannot route `Cmd+V` (`paste:`) inside native
//! `NSOpenPanel` / `NSSavePanel` dialogs (including the `Cmd+Shift+G` "Go to Folder"
//! sheet and search/filename fields).
//!
//! This module:
//! 1. Installs a standard macOS `Edit` menu in `NSApp.mainMenu` (without interfering
//!    with `egui` shortcuts in the main window).
//! 2. Uses native `NSOpenPanel` / `NSSavePanel` on macOS and wires `Cmd+V` while a
//!    dialog is active so that:
//!    - When a text input inside the panel (such as `Cmd+Shift+G` Go to Folder, the
//!      search box, or the Save As filename box) can accept `paste:`, it routes `paste:`
//!      natively to that input.
//!    - When focus is on the file browser list and the clipboard holds a copied local
//!      file/folder (Finder `Cmd+C`) or an existing local path string (`Cmd+Opt+C` or
//!      terminal path), `Cmd+V` immediately jumps the dialog to that folder (or parent
//!      folder of the copied file).

use std::path::{Path, PathBuf};

/// Ensure platform application menus (macOS `Edit` menu) are initialized.
pub fn init_platform_menu() {
    #[cfg(target_os = "macos")]
    macos::init_macos_edit_menu();
}

/// Fluent native file dialog builder matching the subset of `rfd::FileDialog` used by IGV-Rust.
#[derive(Default)]
pub struct FileDialog {
    filters: Vec<(String, Vec<String>)>,
    file_name: Option<String>,
}

impl FileDialog {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn add_filter(mut self, name: impl Into<String>, extensions: &[&str]) -> Self {
        self.filters.push((
            name.into(),
            extensions.iter().map(|s| (*s).to_string()).collect(),
        ));
        self
    }

    pub fn set_file_name(mut self, name: impl Into<String>) -> Self {
        self.file_name = Some(name.into());
        self
    }

    pub fn pick_file(self) -> Option<PathBuf> {
        #[cfg(target_os = "macos")]
        {
            macos::pick_file(&self)
        }
        #[cfg(not(target_os = "macos"))]
        {
            self.into_rfd().pick_file()
        }
    }

    pub fn pick_files(self) -> Option<Vec<PathBuf>> {
        #[cfg(target_os = "macos")]
        {
            macos::pick_files(&self)
        }
        #[cfg(not(target_os = "macos"))]
        {
            self.into_rfd().pick_files()
        }
    }

    pub fn save_file(self) -> Option<PathBuf> {
        #[cfg(target_os = "macos")]
        {
            macos::save_file(&self)
        }
        #[cfg(not(target_os = "macos"))]
        {
            self.into_rfd().save_file()
        }
    }

    #[cfg(not(target_os = "macos"))]
    fn into_rfd(self) -> rfd::FileDialog {
        let mut dialog = rfd::FileDialog::new();
        for (name, exts) in &self.filters {
            let ext_refs: Vec<&str> = exts.iter().map(String::as_str).collect();
            dialog = dialog.add_filter(name, &ext_refs);
        }
        if let Some(name) = self.file_name {
            dialog = dialog.set_file_name(name);
        }
        dialog
    }
}

/// Parse a clipboard string into an existing absolute local filesystem path, if possible.
///
/// Supports:
/// - Plain POSIX paths (`/path/to/file.bam`)
/// - Matching single- or double-quoted paths (`"/path/with spaces/file.bam"`)
/// - Tilde home expansion (`~/data/sample.bam`)
/// - Shell-escaped paths (`/path/with\ spaces/file.bam`)
/// - `file://` URLs copied as plain text (`file:///Users/me/my%20file.bam`)
/// - Multi-line text (uses the first non-empty line that resolves to an existing path)
pub(crate) fn parse_local_path_candidate(raw: &str) -> Option<PathBuf> {
    parse_local_path_candidate_with_home(raw, std::env::var_os("HOME").map(PathBuf::from).as_deref())
}

fn parse_local_path_candidate_with_home(raw: &str, home: Option<&Path>) -> Option<PathBuf> {
    for line in raw.lines() {
        let trimmed = line.trim();
        if trimmed.is_empty() {
            continue;
        }
        if let Some(path) = resolve_single_path_candidate(trimmed, home) {
            return Some(path);
        }
    }
    None
}

fn resolve_single_path_candidate(trimmed: &str, home: Option<&Path>) -> Option<PathBuf> {
    let unquoted = strip_matching_quotes(trimmed).trim();
    if unquoted.is_empty() {
        return None;
    }

    // Handle `file://` URLs pasted as plain text.
    if let Some(rest) = unquoted.strip_prefix("file://") {
        let path_part = rest.strip_prefix("localhost").unwrap_or(rest);
        if path_part.starts_with('/') {
            let decoded = percent_decode(path_part);
            let candidate = PathBuf::from(decoded);
            if candidate.exists() {
                return Some(candidate);
            }
        }
        return None;
    }

    let expanded = expand_tilde(unquoted, home);
    let candidate = PathBuf::from(&expanded);
    if candidate.is_absolute() && candidate.exists() {
        return Some(candidate);
    }

    // Fallback: try unescaping shell-escaped characters (e.g. `\ `, `\(`, `\)`).
    if expanded.contains('\\') {
        let unescaped = unescape_shell_path(&expanded);
        let unescaped_path = PathBuf::from(unescaped);
        if unescaped_path.is_absolute() && unescaped_path.exists() {
            return Some(unescaped_path);
        }
    }

    None
}

fn strip_matching_quotes(s: &str) -> &str {
    if s.len() >= 2 {
        let bytes = s.as_bytes();
        if (bytes[0] == b'"' && bytes[bytes.len() - 1] == b'"')
            || (bytes[0] == b'\'' && bytes[bytes.len() - 1] == b'\'')
        {
            return &s[1..s.len() - 1];
        }
    }
    s
}

fn expand_tilde(s: &str, home: Option<&Path>) -> String {
    if let Some(home) = home {
        if s == "~" {
            return home.to_string_lossy().into_owned();
        }
        if let Some(rest) = s.strip_prefix("~/") {
            return home.join(rest).to_string_lossy().into_owned();
        }
    }
    s.to_string()
}

fn unescape_shell_path(s: &str) -> String {
    let mut out = String::with_capacity(s.len());
    let mut chars = s.chars();
    while let Some(c) = chars.next() {
        if c == '\\' {
            if let Some(next) = chars.next() {
                out.push(next);
            } else {
                out.push('\\');
            }
        } else {
            out.push(c);
        }
    }
    out
}

fn percent_decode(s: &str) -> String {
    let bytes = s.as_bytes();
    let mut out = Vec::with_capacity(bytes.len());
    let mut i = 0;
    while i < bytes.len() {
        if bytes[i] == b'%'
            && i + 2 < bytes.len()
            && let (Some(hi), Some(lo)) = (hex_val(bytes[i + 1]), hex_val(bytes[i + 2]))
        {
            out.push((hi << 4) | lo);
            i += 3;
            continue;
        }
        out.push(bytes[i]);
        i += 1;
    }
    String::from_utf8_lossy(&out).into_owned()
}

fn hex_val(b: u8) -> Option<u8> {
    match b {
        b'0'..=b'9' => Some(b - b'0'),
        b'a'..=b'f' => Some(b - b'a' + 10),
        b'A'..=b'F' => Some(b - b'A' + 10),
        _ => None,
    }
}

#[cfg(target_os = "macos")]
mod macos {
    use super::{FileDialog, parse_local_path_candidate};
    use objc2::rc::{Retained, autoreleasepool};
    use objc2::runtime::{AnyObject, Sel};
    use objc2::{DefinedClass, MainThreadMarker, MainThreadOnly, define_class, msg_send, sel};
    use objc2_app_kit::{
        NSApplication, NSApplicationActivationPolicy, NSEventModifierFlags, NSMenu, NSMenuItem,
        NSMenuItemValidation, NSModalResponseOK, NSOpenPanel, NSPasteboard,
        NSPasteboardTypeFileURL, NSPasteboardTypeString, NSSavePanel, NSWindow,
    };
    use objc2_foundation::{NSArray, NSObject, NSObjectProtocol, NSString, NSURL, ns_string};
    use std::path::PathBuf;

    pub fn init_macos_edit_menu() {
        if let Some(mtm) = MainThreadMarker::new() {
            let _ = ensure_edit_menu_and_find_paste_item(mtm);
        }
    }

    pub fn pick_file(opt: &FileDialog) -> Option<PathBuf> {
        autoreleasepool(|_| {
            let mtm = MainThreadMarker::new()?;
            let _policy = PolicyGuard::new(mtm);
            let _focus = FocusGuard::new(mtm);

            let panel = NSOpenPanel::openPanel(mtm);
            configure_filters(&panel, opt);
            panel.setCanChooseDirectories(false);
            panel.setCanChooseFiles(true);
            panel.setAllowsMultipleSelection(false);

            let save_panel: Retained<NSSavePanel> = Retained::into_super(panel);
            let _paste_guard = PasteMenuGuard::install(mtm, save_panel.clone(), true);

            if save_panel.runModal() == NSModalResponseOK {
                save_panel
                    .URL()
                    .and_then(|u| u.path())
                    .map(|p| PathBuf::from(p.to_string()))
            } else {
                None
            }
        })
    }

    pub fn pick_files(opt: &FileDialog) -> Option<Vec<PathBuf>> {
        autoreleasepool(|_| {
            let mtm = MainThreadMarker::new()?;
            let _policy = PolicyGuard::new(mtm);
            let _focus = FocusGuard::new(mtm);

            let panel = NSOpenPanel::openPanel(mtm);
            configure_filters(&panel, opt);
            panel.setCanChooseDirectories(false);
            panel.setCanChooseFiles(true);
            panel.setAllowsMultipleSelection(true);

            let save_panel: Retained<NSSavePanel> = Retained::into_super(panel);
            let _paste_guard = PasteMenuGuard::install(mtm, save_panel.clone(), true);

            if save_panel.runModal() == NSModalResponseOK {
                let open_panel = save_panel.downcast_ref::<NSOpenPanel>()?;
                let urls = open_panel.URLs();
                let mut results = Vec::with_capacity(urls.len());
                for url in urls {
                    if let Some(p) = url.path() {
                        results.push(PathBuf::from(p.to_string()));
                    }
                }
                if results.is_empty() {
                    None
                } else {
                    Some(results)
                }
            } else {
                None
            }
        })
    }

    pub fn save_file(opt: &FileDialog) -> Option<PathBuf> {
        autoreleasepool(|_| {
            let mtm = MainThreadMarker::new()?;
            let _policy = PolicyGuard::new(mtm);
            let _focus = FocusGuard::new(mtm);

            let panel = NSSavePanel::savePanel(mtm);
            configure_filters(&panel, opt);
            if let Some(file_name) = &opt.file_name {
                panel.setNameFieldStringValue(&NSString::from_str(file_name));
            }

            let _paste_guard = PasteMenuGuard::install(mtm, panel.clone(), false);

            if panel.runModal() == NSModalResponseOK {
                panel
                    .URL()
                    .and_then(|u| u.path())
                    .map(|p| PathBuf::from(p.to_string()))
            } else {
                None
            }
        })
    }

    fn configure_filters(panel: &NSSavePanel, opt: &FileDialog) {
        if opt.filters.is_empty() {
            return;
        }
        let exts: Vec<Retained<NSString>> = opt
            .filters
            .iter()
            .flat_map(|(_, exts)| exts.iter())
            .map(|ext| NSString::from_str(ext))
            .collect();
        if !exts.is_empty() {
            let array = NSArray::from_retained_slice(&exts);
            #[allow(deprecated)]
            panel.setAllowedFileTypes(Some(&array));
        }
    }

    struct FocusGuard {
        key_window: Option<Retained<NSWindow>>,
    }

    impl FocusGuard {
        fn new(mtm: MainThreadMarker) -> Self {
            let app = NSApplication::sharedApplication(mtm);
            Self {
                key_window: app.keyWindow(),
            }
        }
    }

    impl Drop for FocusGuard {
        fn drop(&mut self) {
            if let Some(win) = &self.key_window {
                win.makeKeyAndOrderFront(None);
            }
        }
    }

    struct PolicyGuard {
        app: Retained<NSApplication>,
        initial_policy: NSApplicationActivationPolicy,
    }

    impl PolicyGuard {
        fn new(mtm: MainThreadMarker) -> Self {
            let app = NSApplication::sharedApplication(mtm);
            let initial_policy = app.activationPolicy();
            if initial_policy == NSApplicationActivationPolicy::Prohibited {
                app.setActivationPolicy(NSApplicationActivationPolicy::Accessory);
            }
            Self {
                app,
                initial_policy,
            }
        }
    }

    impl Drop for PolicyGuard {
        fn drop(&mut self) {
            self.app.setActivationPolicy(self.initial_policy);
        }
    }

    fn ensure_edit_menu_and_find_paste_item(mtm: MainThreadMarker) -> Option<Retained<NSMenuItem>> {
        let app = NSApplication::sharedApplication(mtm);
        let menubar = match app.mainMenu() {
            Some(menu) => menu,
            None => {
                let menu = NSMenu::new(mtm);
                let app_item = NSMenuItem::new(mtm);
                let app_submenu = NSMenu::new(mtm);
                app_item.setSubmenu(Some(&app_submenu));
                menu.addItem(&app_item);
                app.setMainMenu(Some(&menu));
                menu
            }
        };

        if let Some(existing) = find_paste_menu_item(&menubar) {
            return Some(existing);
        }

        let edit_menu_item = NSMenuItem::new(mtm);
        let edit_menu = NSMenu::initWithTitle(mtm.alloc(), ns_string!("Edit"));

        let undo_item = make_menu_item(
            mtm,
            ns_string!("Undo"),
            Some(sel!(undo:)),
            ns_string!("z"),
            Some(NSEventModifierFlags::Command),
        );
        let redo_item = make_menu_item(
            mtm,
            ns_string!("Redo"),
            Some(sel!(redo:)),
            ns_string!("z"),
            Some(NSEventModifierFlags::Command | NSEventModifierFlags::Shift),
        );
        let sep1 = NSMenuItem::separatorItem(mtm);
        let cut_item = make_menu_item(
            mtm,
            ns_string!("Cut"),
            Some(sel!(cut:)),
            ns_string!("x"),
            Some(NSEventModifierFlags::Command),
        );
        let copy_item = make_menu_item(
            mtm,
            ns_string!("Copy"),
            Some(sel!(copy:)),
            ns_string!("c"),
            Some(NSEventModifierFlags::Command),
        );
        let paste_item = make_menu_item(
            mtm,
            ns_string!("Paste"),
            Some(sel!(paste:)),
            ns_string!("v"),
            Some(NSEventModifierFlags::Command),
        );
        let delete_item = make_menu_item(
            mtm,
            ns_string!("Delete"),
            Some(sel!(delete:)),
            ns_string!(""),
            None,
        );
        let select_all_item = make_menu_item(
            mtm,
            ns_string!("Select All"),
            Some(sel!(selectAll:)),
            ns_string!("a"),
            Some(NSEventModifierFlags::Command),
        );

        edit_menu.addItem(&undo_item);
        edit_menu.addItem(&redo_item);
        edit_menu.addItem(&sep1);
        edit_menu.addItem(&cut_item);
        edit_menu.addItem(&copy_item);
        edit_menu.addItem(&paste_item);
        edit_menu.addItem(&delete_item);
        edit_menu.addItem(&select_all_item);

        edit_menu_item.setSubmenu(Some(&edit_menu));
        menubar.addItem(&edit_menu_item);

        Some(paste_item)
    }

    fn make_menu_item(
        mtm: MainThreadMarker,
        title: &NSString,
        selector: Option<Sel>,
        key: &NSString,
        modifiers: Option<NSEventModifierFlags>,
    ) -> Retained<NSMenuItem> {
        let item = unsafe {
            NSMenuItem::initWithTitle_action_keyEquivalent(mtm.alloc(), title, selector, key)
        };
        if let Some(mask) = modifiers {
            item.setKeyEquivalentModifierMask(mask);
        }
        item
    }

    fn find_paste_menu_item(menu: &NSMenu) -> Option<Retained<NSMenuItem>> {
        let paste_sel = sel!(paste:);
        let custom_sel = sel!(igvHandlePaste:);
        for item in menu.itemArray() {
            if let Some(act) = item.action()
                && (act == paste_sel || act == custom_sel)
            {
                return Some(item);
            }
            if let Some(sub) = item.submenu()
                && let Some(found) = find_paste_menu_item(&sub)
            {
                return Some(found);
            }
        }
        None
    }

    /// Extract a local filesystem path from the macOS pasteboard (Finder `Cmd+C` file URL
    /// or copied local file/folder path string).
    fn clipboard_local_path() -> Option<PathBuf> {
        let pb = NSPasteboard::generalPasteboard();

        // 1. Prefer Finder file URLs (`public.file-url`), resolving `file:///.file/id=...`
        //    file reference URLs via `filePathURL()`.
        if let Some(items) = pb.pasteboardItems() {
            for item in items {
                if let Some(url_str) = item.stringForType(unsafe { NSPasteboardTypeFileURL })
                    && let Some(path) = file_url_string_to_existing_path(&url_str)
                {
                    return Some(path);
                }
            }
        }
        if let Some(url_str) = pb.stringForType(unsafe { NSPasteboardTypeFileURL })
            && let Some(path) = file_url_string_to_existing_path(&url_str)
        {
            return Some(path);
        }

        // 2. Fallback: plain text path (e.g. Finder `Cmd+Opt+C` Copy as Pathname or Terminal).
        if let Some(text) = pb.stringForType(unsafe { NSPasteboardTypeString }) {
            let rust_str = text.to_string();
            if let Some(path) = parse_local_path_candidate(&rust_str) {
                return Some(path);
            }
        }

        None
    }

    fn file_url_string_to_existing_path(url_str: &NSString) -> Option<PathBuf> {
        let url = NSURL::URLWithString(url_str)?;
        let resolved = url.filePathURL().unwrap_or(url);
        let path_ns = resolved.path()?;
        let path = PathBuf::from(path_ns.to_string());
        if path.exists() { Some(path) } else { None }
    }

    fn native_responder_accepts_paste(app: &NSApplication) -> bool {
        let mtm = MainThreadMarker::from(app);
        let paste_sel = sel!(paste:);
        let probe_item = unsafe {
            NSMenuItem::initWithTitle_action_keyEquivalent(
                mtm.alloc(),
                ns_string!("Paste"),
                Some(paste_sel),
                ns_string!("v"),
            )
        };
        let target = unsafe { app.targetForAction_to_from(paste_sel, None, Some(&*probe_item)) };
        let Some(target) = target else {
            return false;
        };

        let responds_menu_val: bool =
            unsafe { msg_send![&*target, respondsToSelector: sel!(validateMenuItem:)] };
        if responds_menu_val {
            return unsafe { msg_send![&*target, validateMenuItem: &*probe_item] };
        }
        let responds_ui_val: bool =
            unsafe { msg_send![&*target, respondsToSelector: sel!(validateUserInterfaceItem:)] };
        if responds_ui_val {
            return unsafe { msg_send![&*target, validateUserInterfaceItem: &*probe_item] };
        }
        true
    }

    struct PasteHandlerIvars {
        panel: Retained<NSSavePanel>,
        is_open_panel: bool,
    }

    define_class!(
        // SAFETY:
        // - NSObject has no subclassing invariants.
        // - IgvPanelPasteHandler does not implement Drop.
        #[unsafe(super(NSObject))]
        #[thread_kind = MainThreadOnly]
        #[name = "IgvPanelPasteHandler"]
        #[ivars = PasteHandlerIvars]
        struct IgvPanelPasteHandler;

        impl IgvPanelPasteHandler {
            #[unsafe(method(igvHandlePaste:))]
            fn handle_paste(&self, _sender: Option<&AnyObject>) {
                let mtm = MainThreadMarker::from(self);
                let app = NSApplication::sharedApplication(mtm);
                let ivars = self.ivars();

                // 1. If a text field inside the panel (Go to Folder sheet, Search box,
                //    Save As filename field) currently accepts native `paste:`, forward to it.
                let prefer_native =
                    ivars.panel.attachedSheet().is_some() || native_responder_accepts_paste(&app);
                if prefer_native {
                    let probe_item = unsafe {
                        NSMenuItem::initWithTitle_action_keyEquivalent(
                            mtm.alloc(),
                            ns_string!("Paste"),
                            Some(sel!(paste:)),
                            ns_string!("v"),
                        )
                    };
                    let sent =
                        unsafe { app.sendAction_to_from(sel!(paste:), None, Some(&*probe_item)) };
                    if sent {
                        return;
                    }
                }

                // 2. Otherwise, jump the panel to the copied local file/folder's directory.
                if let Some(target_path) = clipboard_local_path() {
                    if target_path.is_dir() {
                        if let Some(dir_str) = target_path.to_str() {
                            let dir_url = NSURL::fileURLWithPath_isDirectory(
                                &NSString::from_str(dir_str),
                                true,
                            );
                            ivars.panel.setDirectoryURL(Some(&dir_url));
                        }
                    } else {
                        if let Some(parent) = target_path.parent()
                            && let Some(parent_str) = parent.to_str()
                        {
                            let dir_url = NSURL::fileURLWithPath_isDirectory(
                                &NSString::from_str(parent_str),
                                true,
                            );
                            ivars.panel.setDirectoryURL(Some(&dir_url));
                        }
                        if !ivars.is_open_panel
                            && let Some(name) = target_path.file_name().and_then(|n| n.to_str())
                        {
                            ivars
                                .panel
                                .setNameFieldStringValue(&NSString::from_str(name));
                        }
                    }
                }
            }
        }

        unsafe impl NSObjectProtocol for IgvPanelPasteHandler {}

        unsafe impl NSMenuItemValidation for IgvPanelPasteHandler {
            #[unsafe(method(validateMenuItem:))]
            fn validate_menu_item(&self, _menu_item: &NSMenuItem) -> bool {
                let mtm = MainThreadMarker::from(self);
                let app = NSApplication::sharedApplication(mtm);
                let ivars = self.ivars();
                ivars.panel.attachedSheet().is_some()
                    || native_responder_accepts_paste(&app)
                    || clipboard_local_path().is_some()
            }
        }
    );

    impl IgvPanelPasteHandler {
        fn new(
            mtm: MainThreadMarker,
            panel: Retained<NSSavePanel>,
            is_open_panel: bool,
        ) -> Retained<Self> {
            let this = mtm.alloc().set_ivars(PasteHandlerIvars {
                panel,
                is_open_panel,
            });
            unsafe { msg_send![super(this), init] }
        }
    }

    struct PasteMenuGuard {
        paste_item: Option<Retained<NSMenuItem>>,
        prev_action: Option<Sel>,
        _handler: Retained<IgvPanelPasteHandler>,
    }

    impl PasteMenuGuard {
        fn install(
            mtm: MainThreadMarker,
            panel: Retained<NSSavePanel>,
            is_open_panel: bool,
        ) -> Self {
            let paste_item = ensure_edit_menu_and_find_paste_item(mtm);
            let handler = IgvPanelPasteHandler::new(mtm, panel, is_open_panel);
            let mut prev_action = None;

            if let Some(ref item) = paste_item {
                prev_action = item.action();
                unsafe {
                    item.setTarget(Some(handler.as_ref()));
                    item.setAction(Some(sel!(igvHandlePaste:)));
                }
            }

            Self {
                paste_item,
                prev_action,
                _handler: handler,
            }
        }
    }

    impl Drop for PasteMenuGuard {
        fn drop(&mut self) {
            // Clear target BEFORE `_handler` is dropped (NSMenuItem holds an unretained target).
            if let Some(ref item) = self.paste_item {
                unsafe {
                    item.setTarget(None);
                    item.setAction(self.prev_action.or(Some(sel!(paste:))));
                }
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::fs;
    use tempfile::tempdir;

    #[test]
    fn parses_plain_and_quoted_existing_paths() {
        let dir = tempdir().unwrap();
        let file = dir.path().join("my sample.bam");
        fs::write(&file, b"ok").unwrap();

        let plain = file.to_string_lossy().into_owned();
        assert_eq!(parse_local_path_candidate(&plain), Some(file.clone()));

        let double_quoted = format!("\"{}\"", plain);
        assert_eq!(
            parse_local_path_candidate(&double_quoted),
            Some(file.clone())
        );

        let single_quoted = format!("'{}'", plain);
        assert_eq!(
            parse_local_path_candidate(&single_quoted),
            Some(file.clone())
        );
    }

    #[test]
    fn parses_shell_escaped_and_file_url_paths() {
        let dir = tempdir().unwrap();
        let file = dir.path().join("sample file (1).vcf");
        fs::write(&file, b"ok").unwrap();

        let escaped = file
            .to_string_lossy()
            .replace(' ', "\\ ")
            .replace('(', "\\(")
            .replace(')', "\\)");
        assert_eq!(parse_local_path_candidate(&escaped), Some(file.clone()));

        let encoded = format!(
            "file://{}",
            file.to_string_lossy().replace(' ', "%20")
        );
        assert_eq!(parse_local_path_candidate(&encoded), Some(file.clone()));
    }

    #[test]
    fn expands_tilde_paths_and_ignores_non_paths() {
        let dir = tempdir().unwrap();
        let sub = dir.path().join("sub");
        fs::create_dir(&sub).unwrap();
        let file = sub.join("ref.fa");
        fs::write(&file, b">chr1\nACGT\n").unwrap();

        assert_eq!(
            parse_local_path_candidate_with_home("~/sub/ref.fa", Some(dir.path())),
            Some(file)
        );
        assert_eq!(
            parse_local_path_candidate_with_home("TP53", Some(dir.path())),
            None
        );
        assert_eq!(
            parse_local_path_candidate_with_home("/nonexistent/path/to/file.bam", Some(dir.path())),
            None
        );
    }
}
