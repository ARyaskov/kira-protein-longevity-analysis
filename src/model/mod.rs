use serde::{Deserialize, Serialize};

pub mod constants;

#[derive(Debug, Clone, Copy, Default, Serialize, Deserialize)]
pub struct Vec3 {
    pub x: f32,
    pub y: f32,
    pub z: f32,
}

impl Vec3 {
    pub fn sub(self, other: Vec3) -> Vec3 {
        Vec3 {
            x: self.x - other.x,
            y: self.y - other.y,
            z: self.z - other.z,
        }
    }

    pub fn add(self, other: Vec3) -> Vec3 {
        Vec3 {
            x: self.x + other.x,
            y: self.y + other.y,
            z: self.z + other.z,
        }
    }

    pub fn dot(self, other: Vec3) -> f32 {
        self.x * other.x + self.y * other.y + self.z * other.z
    }

    pub fn norm(self) -> f32 {
        self.dot(self).sqrt()
    }

    pub fn scale(self, s: f32) -> Vec3 {
        Vec3 {
            x: self.x * s,
            y: self.y * s,
            z: self.z * s,
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum AminoAcid {
    Ala,
    Arg,
    Asn,
    Asp,
    Cys,
    Gln,
    Glu,
    Gly,
    His,
    Ile,
    Leu,
    Lys,
    Met,
    Phe,
    Pro,
    Ser,
    Thr,
    Trp,
    Tyr,
    Val,
    Unknown,
}

impl AminoAcid {
    pub fn from_3letter(code: &str) -> AminoAcid {
        match code.trim() {
            "ALA" => AminoAcid::Ala,
            "ARG" => AminoAcid::Arg,
            "ASN" => AminoAcid::Asn,
            "ASP" => AminoAcid::Asp,
            "CYS" => AminoAcid::Cys,
            "GLN" => AminoAcid::Gln,
            "GLU" => AminoAcid::Glu,
            "GLY" => AminoAcid::Gly,
            "HIS" | "HID" | "HIE" | "HIP" => AminoAcid::His,
            "ILE" => AminoAcid::Ile,
            "LEU" => AminoAcid::Leu,
            "LYS" => AminoAcid::Lys,
            "MET" => AminoAcid::Met,
            "PHE" => AminoAcid::Phe,
            "PRO" => AminoAcid::Pro,
            "SER" => AminoAcid::Ser,
            "THR" => AminoAcid::Thr,
            "TRP" => AminoAcid::Trp,
            "TYR" => AminoAcid::Tyr,
            "VAL" => AminoAcid::Val,
            _ => AminoAcid::Unknown,
        }
    }

    pub fn to_1letter(self) -> char {
        match self {
            AminoAcid::Ala => 'A',
            AminoAcid::Arg => 'R',
            AminoAcid::Asn => 'N',
            AminoAcid::Asp => 'D',
            AminoAcid::Cys => 'C',
            AminoAcid::Gln => 'Q',
            AminoAcid::Glu => 'E',
            AminoAcid::Gly => 'G',
            AminoAcid::His => 'H',
            AminoAcid::Ile => 'I',
            AminoAcid::Leu => 'L',
            AminoAcid::Lys => 'K',
            AminoAcid::Met => 'M',
            AminoAcid::Phe => 'F',
            AminoAcid::Pro => 'P',
            AminoAcid::Ser => 'S',
            AminoAcid::Thr => 'T',
            AminoAcid::Trp => 'W',
            AminoAcid::Tyr => 'Y',
            AminoAcid::Val => 'V',
            AminoAcid::Unknown => 'X',
        }
    }

    pub fn is_hydrophobic(self) -> bool {
        matches!(
            self,
            AminoAcid::Ala
                | AminoAcid::Val
                | AminoAcid::Ile
                | AminoAcid::Leu
                | AminoAcid::Met
                | AminoAcid::Phe
                | AminoAcid::Trp
                | AminoAcid::Tyr
                | AminoAcid::Cys
        )
    }

    pub fn is_oxidation_prone(self) -> bool {
        matches!(
            self,
            AminoAcid::Met | AminoAcid::Cys | AminoAcid::Trp | AminoAcid::Tyr
        )
    }

    pub fn is_deamidation_prone(self) -> bool {
        matches!(self, AminoAcid::Asn | AminoAcid::Gln)
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum IonizableType {
    Acid,
    Base,
    Histidine,
    Tyrosine,
    Cysteine,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Residue {
    pub idx: i32,
    pub aa: AminoAcid,
    pub atom_ca: Vec3,
    pub atom_cb: Option<Vec3>,
    pub atom_n: Option<Vec3>,
    pub atom_c: Option<Vec3>,
    pub is_missing: bool,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Chain {
    pub id: String,
    pub residues: Vec<Residue>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ProteinStructure {
    pub id: String,
    pub chains: Vec<Chain>,
}

#[derive(Debug, Clone, Copy, Serialize, Deserialize, PartialEq, Eq)]
pub enum RosLevel {
    Low,
    Normal,
    High,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Environment {
    pub ph: f32,
    pub ros: RosLevel,
    pub temp_c: f32,
}

#[derive(Debug, Clone, Copy, Serialize, Deserialize)]
pub struct ResidueRef {
    pub chain_index: usize,
    pub residue_index: usize,
}

#[derive(Debug, Clone)]
pub struct SoaPositions {
    pub x: Vec<f32>,
    pub y: Vec<f32>,
    pub z: Vec<f32>,
}

impl SoaPositions {
    pub fn new(points: &[Vec3]) -> Self {
        let mut x = Vec::with_capacity(points.len());
        let mut y = Vec::with_capacity(points.len());
        let mut z = Vec::with_capacity(points.len());
        for p in points {
            x.push(p.x);
            y.push(p.y);
            z.push(p.z);
        }
        Self { x, y, z }
    }
}

#[derive(Debug, Clone)]
pub struct NormalizedProtein {
    pub structure: ProteinStructure,
    pub positions: Vec<Vec3>,
    pub positions_ca: Vec<Vec3>,
    pub residue_refs: Vec<ResidueRef>,
    pub chain_offsets: Vec<usize>,
    pub soa: SoaPositions,
}

#[derive(Debug, Clone)]
pub struct ContactFeatures {
    pub local_contact_count: Vec<u16>,
    pub neighbor_count_large: Vec<u16>,
}

#[derive(Debug, Clone)]
pub struct ExposureFeatures {
    pub exposure_estimate: Vec<f32>,
    pub exposed_hydrophobe: Vec<bool>,
    pub local_packing_score: Vec<f32>,
    pub core_packing: f32,
    pub exposed_hydrophobic_load: f32,
}

#[derive(Debug, Clone)]
pub struct StrainFeatures {
    pub strain_local: Vec<f32>,
    pub strain_index: f32,
}

#[derive(Debug, Clone)]
pub struct PhFeatures {
    pub ionizable: Vec<Option<IonizableType>>,
    pub base_charge_neutral: Vec<i8>,
    pub predicted_charge: Vec<i8>,
    pub electrostatic_delta_e: Vec<f32>,
    pub frustration_hotspot: Vec<bool>,
    pub salt_bridge_total: usize,
    pub salt_bridge_lost: usize,
    pub salt_bridge_lost_weighted: f32,
    pub salt_bridge_lost_involved: Vec<bool>,
    pub electrostatic_risk: f32,
}

#[derive(Debug, Clone)]
pub struct RosFeatures {
    pub oxidation_prone: Vec<bool>,
    pub deamidation_prone: Vec<bool>,
    pub exposed_oxidation_fraction: f32,
    pub ros_risk: f32,
}

#[derive(Debug, Clone)]
pub struct TempFeatures {
    pub temp_risk: f32,
    pub temp_risk_base: f32,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Reason {
    pub tag: String,
    pub value: f32,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub details: Option<serde_json::Value>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ResidueHotspot {
    pub chain: String,
    pub res_idx: i32,
    pub aa: char,
    pub fragility: f32,
    pub flags: Vec<String>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct HotspotSegment {
    pub chain: String,
    pub start: i32,
    pub end: i32,
    pub max_fragility: f32,
    pub tags: Vec<String>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ResidueDetail {
    pub chain: String,
    pub res_idx: i32,
    pub aa: char,
    pub fragility: f32,
    pub flags: Vec<String>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ProteinResult {
    pub protein_id: String,
    pub length: usize,
    pub chains: usize,
    pub robustness: RobustnessSummary,
    pub reasons: Vec<Reason>,
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub hotspots_topk: Vec<ResidueHotspot>,
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub hotspot_segments: Vec<HotspotSegment>,
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub residues: Vec<ResidueDetail>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct RobustnessSummary {
    pub score: f32,
    pub delta_vs_neutral: f32,
    pub verdict: String,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct AnalysisResult {
    pub schema_version: u32,
    pub tool: String,
    pub env: Environment,
    pub results: Vec<ProteinResult>,
}
