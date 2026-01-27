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

    pub fn count_within_cutoff(
        &self,
        positions: &SoaPositions,
        i: usize,
        candidates: &[usize],
        cutoff2: f32,
    ) -> usize {
        match self.kind {
            BackendKind::Scalar => {
                super::scalar::count_within_cutoff_scalar(positions, i, candidates, cutoff2)
            }
            BackendKind::Avx2 => {
                #[cfg(target_arch = "x86_64")]
                unsafe {
                    return super::avx2::count_within_cutoff_avx2(
                        positions, i, candidates, cutoff2,
                    );
                }
                #[cfg(not(target_arch = "x86_64"))]
                {
                    super::scalar::count_within_cutoff_scalar(positions, i, candidates, cutoff2)
                }
            }
            BackendKind::Neon => {
                #[cfg(target_arch = "aarch64")]
                unsafe {
                    return super::neon::count_within_cutoff_neon(
                        positions, i, candidates, cutoff2,
                    );
                }
                #[cfg(not(target_arch = "aarch64"))]
                {
                    super::scalar::count_within_cutoff_scalar(positions, i, candidates, cutoff2)
                }
            }
        }
    }
}

fn detect_simd() -> Option<BackendKind> {
    #[cfg(target_arch = "x86_64")]
    {
        if std::arch::is_x86_feature_detected!("avx2") {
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
