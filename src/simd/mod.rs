pub mod dispatch;
mod scalar;

#[cfg(target_arch = "x86_64")]
mod avx2;

#[cfg(target_arch = "aarch64")]
mod neon;

pub use dispatch::{BackendKind, Dispatcher};
