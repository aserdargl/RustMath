//! Running Lean 4: find `lean`/`lake`, keep a warm Mathlib LSP session and check code.
//!
//! Moved out of `rustmath-core` so the core stays free of processes and I/O.

use std::io::{BufRead, BufReader, Read, Write};
use std::process::{Child, ChildStdin, ChildStdout, Command, Stdio};
use std::sync::{Mutex, OnceLock};

use serde::{Deserialize, Serialize};
use serde_json::{Value, json};

/// Result of running a live Lean 4 compiler check (`lean --stdin`).
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Lean4VerifyResult {
    /// Whether a `lean` binary was found on `PATH`.
    pub available: bool,
    /// `true` if Lean 4 exited with status 0 and zero errors (and no `sorry` warnings).
    pub verified: bool,
    /// Parsed compiler messages / goal states / errors.
    pub messages: Vec<String>,
    /// Combined raw stdout + stderr from Lean 4.
    pub raw_output: String,
}

/// Preload the Mathlib environment used for live checks.
pub fn warmup_lean4_server() {
    let Some(lean_bin) = find_elan_tool("lean") else {
        return;
    };
    let Some(lake_dir) = find_lake_project_dir() else {
        return;
    };
    let Some(lake_bin) = find_elan_tool("lake") else {
        return;
    };
    let warmup_code = "import Mathlib\n\ntheorem _rustmath_warmup : 1 + 1 = 2 := by ring\n";
    let _ = verify_via_persistent_lsp(&lean_bin, &lake_bin, &lake_dir, warmup_code);
}

/// Verify a Lean 4 snippet using a warm persistent Lean 4 LSP server (`lake env lean --server`)
/// when `Mathlib` is imported and a Lake project is available, or `lean --stdin` for standalone code.
/// Never panics if Lean 4 is missing — returns `available: false` with a clear hint.
pub fn verify_lean4_code(lean_code: &str) -> Lean4VerifyResult {
    let Some(lean_bin) = find_elan_tool("lean") else {
        return Lean4VerifyResult {
            available: false,
            verified: false,
            messages: vec![
                "Sistemde `lean` derleyicisi bulunamadı. Lean 4 kurmak için: https://lean-lang.org/lean4/doc/setup.html (elan)".into(),
            ],
            raw_output: String::new(),
        };
    };

    let uses_mathlib = lean_code.contains("import Mathlib");
    // A preconfigured Lean environment can check a single theorem on stdin
    // without initializing a language server or running Lake again.
    let direct = std::env::var("RUSTMATH_LEAN_MODE").as_deref() == Ok("stdin")
        && std::env::var_os("LEAN_PATH").is_some_and(|p| !p.is_empty());
    let lake_dir = if uses_mathlib && !direct {
        find_lake_project_dir()
    } else {
        None
    };
    let lake_bin = if lake_dir.is_some() {
        find_elan_tool("lake")
    } else {
        None
    };

    if let (Some(lake), Some(dir)) = (lake_bin.as_deref(), lake_dir.as_deref())
        && let Ok(result) = verify_via_persistent_lsp(&lean_bin, lake, dir, lean_code) {
            return result;
        }

    let output = match run_lean_stdin(
        &lean_bin,
        lake_bin.as_deref(),
        lake_dir.as_deref(),
        lean_code,
    ) {
        Ok(out) => out,
        Err(e) => {
            return Lean4VerifyResult {
                available: true,
                verified: false,
                messages: vec![format!("Lean 4 çalıştırma hatası: {}", e)],
                raw_output: String::new(),
            };
        }
    };

    let stdout = String::from_utf8_lossy(&output.stdout);
    let stderr = String::from_utf8_lossy(&output.stderr);
    let raw = format!("{}{}", stdout, stderr).trim().to_string();

    let missing_mathlib = !output.status.success()
        && uses_mathlib
        && (raw.contains("unknown module prefix 'Mathlib'")
            || raw.contains("unknown package 'Mathlib'"));

    if missing_mathlib {
        return Lean4VerifyResult {
            available: true,
            verified: false,
            messages: vec![
                "Lean 4 derleyicisi bulundu ancak `Mathlib` paketi bu ortamda kurulu değil.".into(),
                "Mathlib gerektiren teoremler için `RUSTMATH_LEAN_PROJECT` ortam değişkenini bir Lake/Mathlib proje klasörüne yönlendirin.".into(),
            ],
            raw_output: raw,
        };
    }

    let messages: Vec<String> = raw
        .lines()
        .map(str::trim)
        .filter(|l| !l.is_empty())
        .map(str::to_string)
        .collect();
    let has_sorry_warn = is_sorry_diagnostic(&raw);
    Lean4VerifyResult {
        available: true,
        verified: output.status.success() && !has_sorry_warn,
        messages,
        raw_output: raw,
    }
}

fn is_sorry_diagnostic(message: &str) -> bool {
    message.contains("declaration uses `sorry`") || message.contains("declaration uses 'sorry'")
}

fn configure_no_window(_cmd: &mut Command) {
    #[cfg(windows)]
    {
        use std::os::windows::process::CommandExt;
        const CREATE_NO_WINDOW: u32 = 0x0800_0000;
        _cmd.creation_flags(CREATE_NO_WINDOW);
    }
}

struct LeanLspSession {
    child: Child,
    stdin: ChildStdin,
    stdout: BufReader<ChildStdout>,
    lake_dir: std::path::PathBuf,
    doc_uri: String,
    opened: bool,
    version: i64,
    next_req_id: i64,
}

impl Drop for LeanLspSession {
    fn drop(&mut self) {
        let _ = self.child.kill();
        let _ = self.child.wait();
    }
}

static LEAN_LSP_SESSION: OnceLock<Mutex<Option<LeanLspSession>>> = OnceLock::new();

fn path_to_file_uri(path: &std::path::Path) -> String {
    let raw = path.to_string_lossy().replace('\\', "/");
    let mut encoded = String::with_capacity(raw.len() + 16);
    if raw.starts_with('/') {
        encoded.push_str("file://");
    } else {
        encoded.push_str("file:///");
    }
    for b in raw.as_bytes() {
        match *b {
            b'A'..=b'Z' | b'a'..=b'z' | b'0'..=b'9' | b'-' | b'_' | b'.' | b'~' | b'/' | b':' => {
                encoded.push(*b as char);
            }
            _ => {
                encoded.push_str(&format!("%{:02X}", b));
            }
        }
    }
    encoded
}

impl LeanLspSession {
    fn start(
        lean_bin: &std::path::Path,
        lake_bin: &std::path::Path,
        lake_dir: &std::path::Path,
    ) -> std::io::Result<Self> {
        let mut cmd = Command::new(lake_bin);
        cmd.args(["env", "lean", "--server"])
            .current_dir(lake_dir)
            .stdin(Stdio::piped())
            .stdout(Stdio::piped())
            .stderr(Stdio::null());
        if let Some(bin_dir) = lean_bin.parent().filter(|p| !p.as_os_str().is_empty()) {
            let cur_path = std::env::var_os("PATH").unwrap_or_default();
            let mut paths = vec![bin_dir.to_path_buf()];
            paths.extend(std::env::split_paths(&cur_path));
            if let Ok(joined) = std::env::join_paths(paths) {
                cmd.env("PATH", joined);
            }
        }
        configure_no_window(&mut cmd);

        let mut child = cmd.spawn()?;
        let stdin = child.stdin.take().ok_or_else(|| {
            std::io::Error::new(
                std::io::ErrorKind::BrokenPipe,
                "lean --server stdin missing",
            )
        })?;
        let stdout = child.stdout.take().ok_or_else(|| {
            std::io::Error::new(
                std::io::ErrorKind::BrokenPipe,
                "lean --server stdout missing",
            )
        })?;

        let root_uri = path_to_file_uri(lake_dir);
        let doc_uri = path_to_file_uri(&lake_dir.join("RustmathLean.lean"));

        let mut sess = Self {
            child,
            stdin,
            stdout: BufReader::new(stdout),
            lake_dir: lake_dir.to_path_buf(),
            doc_uri,
            opened: false,
            version: 0,
            next_req_id: 2,
        };

        sess.send_msg(&json!({
            "jsonrpc": "2.0",
            "id": 1,
            "method": "initialize",
            "params": {
                "processId": std::process::id(),
                "rootUri": root_uri,
                "capabilities": {}
            }
        }))?;

        loop {
            let msg = sess.recv_msg()?;
            if msg.get("id").and_then(Value::as_i64) == Some(1) {
                break;
            }
        }

        sess.send_msg(&json!({
            "jsonrpc": "2.0",
            "method": "initialized",
            "params": {}
        }))?;

        Ok(sess)
    }

    fn send_msg(&mut self, value: &Value) -> std::io::Result<()> {
        let body = serde_json::to_vec(value)
            .map_err(|e| std::io::Error::new(std::io::ErrorKind::InvalidData, e))?;
        let header = format!("Content-Length: {}\r\n\r\n", body.len());
        self.stdin.write_all(header.as_bytes())?;
        self.stdin.write_all(&body)?;
        self.stdin.flush()
    }

    fn recv_msg(&mut self) -> std::io::Result<Value> {
        let mut content_len: Option<usize> = None;
        let mut line = String::new();
        loop {
            line.clear();
            let n = self.stdout.read_line(&mut line)?;
            if n == 0 {
                return Err(std::io::Error::new(
                    std::io::ErrorKind::UnexpectedEof,
                    "lean --server closed stdout",
                ));
            }
            let trimmed = line.trim();
            if trimmed.is_empty() {
                break;
            }
            if let Some((k, v)) = trimmed.split_once(':')
                && k.trim().eq_ignore_ascii_case("content-length") {
                    content_len = v.trim().parse::<usize>().ok();
                }
        }
        let len = content_len.ok_or_else(|| {
            std::io::Error::new(std::io::ErrorKind::InvalidData, "missing Content-Length")
        })?;
        let mut buf = vec![0u8; len];
        self.stdout.read_exact(&mut buf)?;
        serde_json::from_slice(&buf)
            .map_err(|e| std::io::Error::new(std::io::ErrorKind::InvalidData, e))
    }

    fn check_code(&mut self, code: &str) -> std::io::Result<Lean4VerifyResult> {
        self.version += 1;
        let ver = self.version;
        if !self.opened {
            self.send_msg(&json!({
                "jsonrpc": "2.0",
                "method": "textDocument/didOpen",
                "params": {
                    "textDocument": {
                        "uri": self.doc_uri,
                        "languageId": "lean4",
                        "version": ver,
                        "text": code
                    }
                }
            }))?;
            self.opened = true;
        } else {
            self.send_msg(&json!({
                "jsonrpc": "2.0",
                "method": "textDocument/didChange",
                "params": {
                    "textDocument": {
                        "uri": self.doc_uri,
                        "version": ver
                    },
                    "contentChanges": [{ "text": code }]
                }
            }))?;
        }

        let req_id = self.next_req_id;
        self.next_req_id += 1;
        self.send_msg(&json!({
            "jsonrpc": "2.0",
            "id": req_id,
            "method": "textDocument/waitForDiagnostics",
            "params": {
                "uri": self.doc_uri,
                "version": ver
            }
        }))?;

        let mut latest_diags = None;
        loop {
            let msg = self.recv_msg()?;
            let method = msg.get("method").and_then(Value::as_str);

            // Acknowledge server-to-client requests (e.g. registerCapability, inlayHint/refresh)
            if let (Some(_), Some(id_val)) = (method, msg.get("id")) {
                let _ = self.send_msg(&json!({
                    "jsonrpc": "2.0",
                    "id": id_val,
                    "result": Value::Null
                }));
            }

            if method == Some("textDocument/publishDiagnostics")
                && let Some(params) = msg.get("params")
                    && params.get("uri").and_then(Value::as_str) == Some(self.doc_uri.as_str())
                        && params.get("version").and_then(Value::as_i64) == Some(ver)
                        && let Some(arr) = params.get("diagnostics").and_then(Value::as_array) {
                            latest_diags = Some(arr.clone());
                        }

            if method.is_none() && msg.get("id").and_then(Value::as_i64) == Some(req_id) {
                if msg.get("error").is_some() || msg.get("result").is_none() {
                    return Err(std::io::Error::other(
                        "Lean did not complete the diagnostic request",
                    ));
                }
                break;
            }
        }

        let latest_diags = latest_diags.ok_or_else(|| {
            std::io::Error::other("Lean did not publish diagnostics for the current source")
        })?;
        let mut has_error = false;
        let mut has_sorry = false;
        let mut raw_parts = Vec::new();
        let mut messages = Vec::new();

        for d in &latest_diags {
            let sev = d.get("severity").and_then(Value::as_i64).unwrap_or(1);
            if sev == 1 {
                has_error = true;
            }
            let text = d.get("message").and_then(Value::as_str).unwrap_or("");
            if is_sorry_diagnostic(text) {
                has_sorry = true;
            }
            let line_no = d
                .pointer("/range/start/line")
                .and_then(Value::as_i64)
                .map(|l| l + 1);
            let prefix = match (sev, line_no) {
                (1, Some(l)) => format!("Satır {} (hata): ", l),
                (2, Some(l)) => format!("Satır {} (uyarı): ", l),
                (_, Some(l)) => format!("Satır {}: ", l),
                _ => String::new(),
            };
            if !text.trim().is_empty() {
                let formatted = format!("{}{}", prefix, text.trim());
                raw_parts.push(formatted.clone());
                for ln in formatted.lines().map(str::trim).filter(|l| !l.is_empty()) {
                    messages.push(ln.to_string());
                }
            }
        }

        Ok(Lean4VerifyResult {
            available: true,
            verified: !has_error && !has_sorry,
            messages,
            raw_output: raw_parts.join("\n"),
        })
    }
}

fn verify_via_persistent_lsp(
    lean_bin: &std::path::Path,
    lake_bin: &std::path::Path,
    lake_dir: &std::path::Path,
    lean_code: &str,
) -> std::io::Result<Lean4VerifyResult> {
    let lock = LEAN_LSP_SESSION.get_or_init(|| Mutex::new(None));
    let mut guard = lock.lock().unwrap_or_else(|e| e.into_inner());

    for _attempt in 0..2 {
        let need_spawn = match guard.as_mut() {
            Some(sess) => {
                sess.lake_dir != lake_dir || sess.child.try_wait().ok().flatten().is_some()
            }
            None => true,
        };
        if need_spawn {
            *guard = Some(LeanLspSession::start(lean_bin, lake_bin, lake_dir)?);
        }
        if let Some(sess) = guard.as_mut() {
            match sess.check_code(lean_code) {
                Ok(res) => return Ok(res),
                Err(_) => {
                    *guard = None;
                }
            }
        }
    }

    Err(std::io::Error::new(
        std::io::ErrorKind::BrokenPipe,
        "persistent lean --server failed",
    ))
}

fn find_elan_tool(tool: &str) -> Option<std::path::PathBuf> {
    let exe_name = if cfg!(windows) {
        format!("{}.exe", tool)
    } else {
        tool.to_string()
    };

    let mut path_cmd = Command::new(tool);
    path_cmd
        .arg("--version")
        .stdout(Stdio::null())
        .stderr(Stdio::null());
    configure_no_window(&mut path_cmd);
    if path_cmd.status().map(|s| s.success()).unwrap_or(false) {
        return Some(std::path::PathBuf::from(tool));
    }

    let mut candidates = Vec::new();
    if let Some(elan_home) = std::env::var_os("ELAN_HOME") {
        candidates.push(
            std::path::PathBuf::from(elan_home)
                .join("bin")
                .join(&exe_name),
        );
    }
    if let Some(home) = std::env::var_os("USERPROFILE") {
        candidates.push(
            std::path::PathBuf::from(home)
                .join(".elan")
                .join("bin")
                .join(&exe_name),
        );
    }
    if let Some(home) = std::env::var_os("HOME") {
        candidates.push(
            std::path::PathBuf::from(home)
                .join(".elan")
                .join("bin")
                .join(&exe_name),
        );
    }
    #[cfg(windows)]
    if let Some(local_app_data) = std::env::var_os("LOCALAPPDATA") {
        candidates.push(
            std::path::PathBuf::from(local_app_data)
                .join("elan")
                .join("bin")
                .join(&exe_name),
        );
    }

    candidates.into_iter().find(|p| p.is_file())
}

fn is_lake_project(p: &std::path::Path) -> bool {
    p.join("lakefile.toml").is_file() || p.join("lakefile.lean").is_file()
}

fn find_lake_project_dir() -> Option<std::path::PathBuf> {
    if let Some(env_dir) = std::env::var_os("RUSTMATH_LEAN_PROJECT") {
        let p = std::path::PathBuf::from(env_dir);
        if is_lake_project(&p) {
            return Some(p);
        }
    }
    if let Ok(mut cur) = std::env::current_dir() {
        loop {
            if is_lake_project(&cur) {
                return Some(cur);
            }
            if !cur.pop() {
                break;
            }
        }
    }
    for home_var in ["USERPROFILE", "HOME"] {
        if let Some(home) = std::env::var_os(home_var) {
            let base = std::path::PathBuf::from(home).join(".rustmath");
            for name in ["rustmath_lean", "mathlib"] {
                let candidate = base.join(name);
                if is_lake_project(&candidate) {
                    return Some(candidate);
                }
            }
        }
    }
    None
}

fn run_lean_stdin(
    lean_bin: &std::path::Path,
    lake_bin: Option<&std::path::Path>,
    lake_dir: Option<&std::path::Path>,
    lean_code: &str,
) -> std::io::Result<std::process::Output> {
    let mut cmd = if let (Some(lake), Some(dir)) = (lake_bin, lake_dir) {
        let mut c = Command::new(lake);
        c.args(["env", "lean", "--stdin"]).current_dir(dir);
        c
    } else {
        let mut c = Command::new(lean_bin);
        c.arg("--stdin");
        c
    };
    if let Some(bin_dir) = lean_bin.parent().filter(|p| !p.as_os_str().is_empty()) {
        let cur_path = std::env::var_os("PATH").unwrap_or_default();
        let mut paths = vec![bin_dir.to_path_buf()];
        paths.extend(std::env::split_paths(&cur_path));
        if let Ok(joined) = std::env::join_paths(paths) {
            cmd.env("PATH", joined);
        }
    }
    cmd.stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped());
    configure_no_window(&mut cmd);

    let mut child = cmd.spawn()?;
    if let Some(mut stdin) = child.stdin.take() {
        let _ = stdin.write_all(lean_code.as_bytes());
    }
    child.wait_with_output()
}
