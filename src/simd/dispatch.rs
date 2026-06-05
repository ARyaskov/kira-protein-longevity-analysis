use crate::model::SoaPositions;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum BackendKind {
    Scalar,
    Avx2,
    Neon,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum BackendRequest {
    Scalar,
    Simd,
}

#[derive(Debug, Clone, Copy)]
pub struct Dispatcher {
    kind: BackendKind,
}

impl Dispatcher {
    pub fn new(request: BackendRequest) -> Self {
        let kind = match request {
            BackendRequest::Scalar => BackendKind::Scalar,
            BackendRequest::Simd => detect_simd().unwrap_or(BackendKind::Scalar),
        };
        Self { kind }
    }

    pub fn kind(&self) -> BackendKind {
        self.kind
    }

    #[inline]
    pub fn count_within_cutoff(
        &self,
        positions: &SoaPositions,
        query: usize,
        candidates: &[u32],
        cutoff2: f32,
    ) -> usize {
        match self.kind {
            BackendKind::Scalar => {
                super::scalar::count_within_cutoff_scalar(positions, query, candidates, cutoff2)
            }
            BackendKind::Avx2 => count_avx2_or_scalar(positions, query, candidates, cutoff2),
            BackendKind::Neon => count_neon_or_scalar(positions, query, candidates, cutoff2),
        }
    }
}

fn detect_simd() -> Option<BackendKind> {
    #[cfg(target_arch = "x86_64")]
    {
        // Kernel uses FMA3; both features go together on Haswell+ but check explicitly.
        if std::arch::is_x86_feature_detected!("avx2") && std::arch::is_x86_feature_detected!("fma")
        {
            return Some(BackendKind::Avx2);
        }
    }
    #[cfg(target_arch = "aarch64")]
    {
        if std::arch::is_aarch64_feature_detected!("neon") {
            return Some(BackendKind::Neon);
        }
    }
    None
}

#[inline]
fn count_avx2_or_scalar(
    positions: &SoaPositions,
    query: usize,
    candidates: &[u32],
    cutoff2: f32,
) -> usize {
    #[cfg(target_arch = "x86_64")]
    {
        // SAFETY: BackendKind::Avx2 is only chosen after `is_x86_feature_detected!("avx2")`.
        unsafe { super::avx2::count_within_cutoff_avx2(positions, query, candidates, cutoff2) }
    }
    #[cfg(not(target_arch = "x86_64"))]
    {
        super::scalar::count_within_cutoff_scalar(positions, query, candidates, cutoff2)
    }
}

#[inline]
fn count_neon_or_scalar(
    positions: &SoaPositions,
    query: usize,
    candidates: &[u32],
    cutoff2: f32,
) -> usize {
    #[cfg(target_arch = "aarch64")]
    {
        // SAFETY: BackendKind::Neon is only chosen after `is_aarch64_feature_detected!("neon")`.
        unsafe { super::neon::count_within_cutoff_neon(positions, query, candidates, cutoff2) }
    }
    #[cfg(not(target_arch = "aarch64"))]
    {
        super::scalar::count_within_cutoff_scalar(positions, query, candidates, cutoff2)
    }
}
