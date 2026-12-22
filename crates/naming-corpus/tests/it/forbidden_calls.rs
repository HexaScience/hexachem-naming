//! One canary for each call that the root `clippy.toml` forbids.
//!
//! Clippy skips an entry whose function has moved or gone, and nothing fails. Here every call is
//! expected to be refused, so an entry that stops working breaks `make clippy`.
//! `scripts/check_architecture.py` compares the names with the entries.

/// Names a forbidden function without calling it.
macro_rules! canary {
    ($name:literal, $function:expr) => {{
        #[expect(clippy::disallowed_methods, reason = $name)]
        let _ = $function;
    }};
}

#[expect(dead_code, reason = "Clippy reads it, nothing runs it")]
fn canaries() {
    canary!("std::fs::read", std::fs::read::<&str>);
    canary!("std::fs::read_to_string", std::fs::read_to_string::<&str>);
    canary!("std::fs::write", std::fs::write::<&str, &str>);
    canary!("std::env::temp_dir", std::env::temp_dir);
    canary!("std::thread::spawn", std::thread::spawn::<fn(), ()>);
    canary!("std::thread::sleep", std::thread::sleep);
    canary!("std::sync::mpsc::channel", std::sync::mpsc::channel::<u8>);
    canary!(
        "std::sync::mpsc::Receiver::recv",
        std::sync::mpsc::Receiver::<u8>::recv
    );
    canary!(
        "std::process::Command::new",
        std::process::Command::new::<&str>
    );
    canary!(
        "std::net::TcpListener::bind",
        std::net::TcpListener::bind::<&str>
    );
    canary!(
        "std::net::TcpStream::connect",
        std::net::TcpStream::connect::<&str>
    );
    canary!(
        "std::net::TcpStream::connect_timeout",
        std::net::TcpStream::connect_timeout
    );
    canary!(
        "std::net::UdpSocket::bind",
        std::net::UdpSocket::bind::<&str>
    );
    canary!(
        "std::time::Duration::from_secs_f32",
        std::time::Duration::from_secs_f32
    );
    canary!(
        "std::time::Duration::from_secs_f64",
        std::time::Duration::from_secs_f64
    );
}
