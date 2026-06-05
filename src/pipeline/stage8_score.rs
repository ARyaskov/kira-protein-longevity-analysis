use serde_json::json;

use crate::model::{
    Environment, ExposureFeatures, HotspotSegment, NormalizedProtein, PhFeatures, ProteinResult,
    Reason, ResidueDetail, ResidueHotspot, RobustnessSummary, RosFeatures, StrainFeatures,
    TempFeatures, constants,
};
use crate::pipeline::clamp01;

const FLAG_OXIDATION_PRONE: &str = "oxidation_prone";
const FLAG_DEAMIDATION_PRONE: &str = "deamidation_prone";
const FLAG_EXPOSED_HYDROPHOBE: &str = "exposed_hydrophobe";
const FLAG_SALT_BRIDGE_LOSS: &str = "salt_bridge_loss";
const FLAG_ELECTROSTATIC_FRUSTRATION_HOTSPOT: &str = "electrostatic_frustration_hotspot";
const TAG_SURFACE_PATCH: &str = "surface_patch";
const TAG_ROS_SENSITIVE: &str = "ros_sensitive";

const F_OX: u8 = 1 << 0;
const F_DEAM: u8 = 1 << 1;
const F_EXPHY: u8 = 1 << 2;
const F_SBL: u8 = 1 << 3;
const F_FRUST: u8 = 1 << 4;

pub fn run(
    protein: &NormalizedProtein,
    _contacts: &crate::model::ContactFeatures,
    exposure: &ExposureFeatures,
    strain: &StrainFeatures,
    ph: &PhFeatures,
    ros: &RosFeatures,
    temp: &TempFeatures,
    env: &Environment,
) -> ProteinResult {
    let length = protein.positions.len();
    let chains = protein.structure.chains.len();

    let packing_risk = 1.0 - exposure.core_packing;
    let exposed_risk = exposure.exposed_hydrophobic_load;
    let strain_risk = strain.strain_index;
    let salt_bridge_loss_fraction = if ph.salt_bridge_total > 0 {
        ph.salt_bridge_lost as f32 / ph.salt_bridge_total as f32
    } else {
        0.0
    };
    let ph_risk = ph.electrostatic_risk.max(salt_bridge_loss_fraction);
    let ros_risk = ros.ros_risk;
    let temp_risk = temp.temp_risk;

    let weighted_risk = constants::WEIGHT_PACKING * packing_risk
        + constants::WEIGHT_EXPOSED * exposed_risk
        + constants::WEIGHT_STRAIN * strain_risk
        + constants::WEIGHT_PH * ph_risk
        + constants::WEIGHT_ROS * ros_risk
        + constants::WEIGHT_TEMP * temp_risk;

    let robustness = clamp01(1.0 - weighted_risk);

    let ros_neutral = ros.exposed_oxidation_fraction * constants::ROS_NORMAL_SCALE;
    let ph_risk_neutral = if (env.ph - 7.4).abs() < 1e-3 {
        ph_risk
    } else {
        0.0
    };
    let weighted_risk_neutral = constants::WEIGHT_PACKING * packing_risk
        + constants::WEIGHT_EXPOSED * exposed_risk
        + constants::WEIGHT_STRAIN * strain_risk
        + constants::WEIGHT_PH * ph_risk_neutral
        + constants::WEIGHT_ROS * ros_neutral
        + constants::WEIGHT_TEMP * temp.temp_risk_base;
    let robustness_neutral = clamp01(1.0 - weighted_risk_neutral);
    let delta_vs_neutral = robustness - robustness_neutral;

    let verdict = if robustness >= 0.70 {
        "ACCEPT"
    } else if robustness >= 0.45 {
        "REVIEW"
    } else {
        "REJECT"
    };

    let reasons = build_reasons(
        packing_risk,
        exposed_risk,
        strain_risk,
        ph_risk,
        ros_risk,
        temp_risk,
        salt_bridge_loss_fraction,
        ph,
    );

    let (residues, hotspots_topk, hotspot_segments) =
        fragility_outputs(protein, exposure, strain, ph, ros, env);

    let mut final_verdict = verdict.to_string();
    let mut final_robustness = robustness;
    let mut reasons = reasons;
    if insufficient_atoms(protein) {
        final_verdict = "REVIEW".to_string();
        final_robustness = final_robustness.min(0.44);
        reasons.insert(
            0,
            Reason {
                tag: "input:insufficient_atoms".to_string(),
                value: 1.0,
                details: None,
            },
        );
    }

    ProteinResult {
        protein_id: protein.structure.id.clone(),
        length,
        chains,
        robustness: RobustnessSummary {
            score: final_robustness,
            delta_vs_neutral,
            verdict: final_verdict,
        },
        reasons,
        hotspots_topk,
        hotspot_segments,
        residues,
    }
}

fn build_reasons(
    packing_risk: f32,
    exposed_risk: f32,
    strain_risk: f32,
    ph_risk: f32,
    ros_risk: f32,
    temp_risk: f32,
    salt_bridge_loss_fraction: f32,
    ph: &PhFeatures,
) -> Vec<Reason> {
    // (contribution, Reason) → sort by contribution desc, tag asc.
    let mut items: Vec<(f32, Reason)> = Vec::with_capacity(7);
    items.push((
        packing_risk * constants::WEIGHT_PACKING,
        plain_reason(
            "packing:low_core_packing",
            packing_risk,
            constants::WEIGHT_PACKING,
        ),
    ));
    items.push((
        exposed_risk * constants::WEIGHT_EXPOSED,
        plain_reason(
            "surface:exposed_hydrophobic_load",
            exposed_risk,
            constants::WEIGHT_EXPOSED,
        ),
    ));
    items.push((
        strain_risk * constants::WEIGHT_STRAIN,
        plain_reason(
            "strain:high_turn_strain",
            strain_risk,
            constants::WEIGHT_STRAIN,
        ),
    ));
    items.push((
        ph_risk * constants::WEIGHT_PH,
        Reason {
            tag: "ph:risk_combined".to_string(),
            value: ph_risk,
            details: Some(json!({
                "electrostatic_risk": ph.electrostatic_risk,
                "salt_bridge_loss_fraction": salt_bridge_loss_fraction,
                "contribution": ph_risk * constants::WEIGHT_PH,
            })),
        },
    ));
    items.push((
        0.0,
        Reason {
            tag: "ph:salt_bridge_loss".to_string(),
            value: salt_bridge_loss_fraction,
            details: Some(json!({
                "lost": ph.salt_bridge_lost,
                "total": ph.salt_bridge_total,
            })),
        },
    ));
    items.push((
        ros_risk * constants::WEIGHT_ROS,
        plain_reason("ros:oxidation_exposed", ros_risk, constants::WEIGHT_ROS),
    ));
    items.push((
        temp_risk * constants::WEIGHT_TEMP,
        plain_reason("temp:sensitivity", temp_risk, constants::WEIGHT_TEMP),
    ));

    items.sort_by(|a, b| {
        b.0.partial_cmp(&a.0)
            .unwrap_or(std::cmp::Ordering::Equal)
            .then_with(|| a.1.tag.cmp(&b.1.tag))
    });
    items.into_iter().map(|(_, r)| r).collect()
}

fn plain_reason(tag: &str, value: f32, weight: f32) -> Reason {
    Reason {
        tag: tag.to_string(),
        value,
        details: Some(json!({"contribution": value * weight})),
    }
}

fn insufficient_atoms(protein: &NormalizedProtein) -> bool {
    let mut missing = 0usize;
    let mut total = 0usize;
    for chain in &protein.structure.chains {
        for residue in &chain.residues {
            total += 1;
            if residue.is_missing {
                missing += 1;
            }
        }
    }
    total < 10 || missing as f32 / total.max(1) as f32 > 0.5
}

fn fragility_outputs(
    protein: &NormalizedProtein,
    exposure: &ExposureFeatures,
    strain: &StrainFeatures,
    ph: &PhFeatures,
    ros: &RosFeatures,
    env: &Environment,
) -> (Vec<ResidueDetail>, Vec<ResidueHotspot>, Vec<HotspotSegment>) {
    let n = protein.positions.len();
    let mut frag_score = Vec::with_capacity(n);
    let mut flag_bits = Vec::with_capacity(n);
    let mut residues = Vec::with_capacity(n);

    let ros_scale = match env.ros {
        crate::model::RosLevel::Low => constants::ROS_LOW_SCALE,
        crate::model::RosLevel::Normal => constants::ROS_NORMAL_SCALE,
        crate::model::RosLevel::High => constants::ROS_HIGH_SCALE,
    };

    for (i, residue_ref) in protein.residue_refs.iter().enumerate() {
        let chain_idx = residue_ref.chain_index as usize;
        let res_idx = residue_ref.residue_index as usize;
        let residue = &protein.structure.chains[chain_idx].residues[res_idx];

        let mut frag = 0.0f32;
        frag += 0.25 * (1.0 - exposure.local_packing_score[i]);
        let exposed = exposure.exposed_hydrophobe[i];
        if exposed {
            frag += 0.15;
        }
        frag += 0.2 * strain.strain_local[i];
        let ox = ros.oxidation_prone[i];
        let high_ros = ox && exposure.exposure_estimate[i] > 0.6;
        if high_ros {
            frag += 0.15 * ros_scale;
        }
        let sbl = ph.salt_bridge_lost_involved[i];
        if sbl {
            frag += 0.1;
        }
        let frust = ph.frustration_hotspot[i];
        if frust {
            frag += 0.15;
        }
        let frag = clamp01(frag);

        let deam = ros.deamidation_prone[i];
        let mut bits = 0u8;
        if ox {
            bits |= F_OX;
        }
        if deam {
            bits |= F_DEAM;
        }
        if exposed {
            bits |= F_EXPHY;
        }
        if sbl {
            bits |= F_SBL;
        }
        if frust {
            bits |= F_FRUST;
        }

        frag_score.push(frag);
        flag_bits.push(bits);

        residues.push(ResidueDetail {
            chain: protein.structure.chains[chain_idx].id.clone(),
            res_idx: residue.idx,
            aa: protein.aa_seq[i].to_1letter(),
            fragility: frag,
            flags: bits_to_flags(bits),
        });
    }

    let hotspots_topk = build_topk(protein, &frag_score, &flag_bits);
    let hotspot_segments = build_segments(protein, &frag_score, &flag_bits);

    (residues, hotspots_topk, hotspot_segments)
}

fn build_topk(
    protein: &NormalizedProtein,
    frag_score: &[f32],
    flag_bits: &[u8],
) -> Vec<ResidueHotspot> {
    let n = frag_score.len();
    if n == 0 {
        return Vec::new();
    }
    let k = constants::HOTSPOT_TOPK.min(n);

    // select_nth_unstable_by → top-k at slice front, then sort just those k.
    let mut idx: Vec<u32> = (0..n as u32).collect();
    let (top, _, _) = idx.select_nth_unstable_by(k.saturating_sub(1), |&a, &b| {
        let av = frag_score[a as usize];
        let bv = frag_score[b as usize];
        bv.partial_cmp(&av)
            .unwrap_or(std::cmp::Ordering::Equal)
            .then_with(|| a.cmp(&b))
    });
    let top_len = top.len() + 1;
    let mut head: Vec<u32> = idx[..top_len].to_vec();
    head.sort_by(|&a, &b| {
        let av = frag_score[a as usize];
        let bv = frag_score[b as usize];
        bv.partial_cmp(&av)
            .unwrap_or(std::cmp::Ordering::Equal)
            .then_with(|| a.cmp(&b))
    });
    head.truncate(k);

    head.into_iter()
        .map(|i| {
            let i = i as usize;
            let r = protein.residue_refs[i];
            let chain = &protein.structure.chains[r.chain_index as usize];
            let residue = &chain.residues[r.residue_index as usize];
            ResidueHotspot {
                chain: chain.id.clone(),
                res_idx: residue.idx,
                aa: protein.aa_seq[i].to_1letter(),
                fragility: frag_score[i],
                flags: bits_to_flags(flag_bits[i]),
            }
        })
        .collect()
}

fn build_segments(
    protein: &NormalizedProtein,
    frag_score: &[f32],
    flag_bits: &[u8],
) -> Vec<HotspotSegment> {
    let mut out = Vec::new();

    for (chain_idx, (start, end)) in protein.chain_ranges().enumerate() {
        let chain = &protein.structure.chains[chain_idx];
        let mut seg_start: Option<usize> = None;
        let mut seg_max = 0.0f32;
        let mut seg_bits: u8 = 0;

        let close = |out: &mut Vec<HotspotSegment>, s: usize, e: usize, mx: f32, bits: u8| {
            let s_residue = protein.residue_refs[s];
            let e_residue = protein.residue_refs[e];
            let mut tags = Vec::new();
            if bits & F_EXPHY != 0 {
                tags.push(TAG_SURFACE_PATCH.to_string());
            }
            if bits & F_OX != 0 {
                tags.push(TAG_ROS_SENSITIVE.to_string());
            }
            out.push(HotspotSegment {
                chain: chain.id.clone(),
                start: chain.residues[s_residue.residue_index as usize].idx,
                end: chain.residues[e_residue.residue_index as usize].idx,
                max_fragility: mx,
                tags,
            });
        };

        for i in start..end {
            let frag = frag_score[i];
            if frag >= constants::HOTSPOT_THRESHOLD {
                if seg_start.is_none() {
                    seg_start = Some(i);
                    seg_max = frag;
                    seg_bits = 0;
                } else if frag > seg_max {
                    seg_max = frag;
                }
                seg_bits |= flag_bits[i];
            } else if let Some(s) = seg_start.take() {
                close(&mut out, s, i - 1, seg_max, seg_bits);
            }
        }
        if let Some(s) = seg_start {
            close(&mut out, s, end - 1, seg_max, seg_bits);
        }
    }

    out
}

fn bits_to_flags(bits: u8) -> Vec<String> {
    let mut out = Vec::new();
    if bits & F_OX != 0 {
        out.push(FLAG_OXIDATION_PRONE.to_string());
    }
    if bits & F_DEAM != 0 {
        out.push(FLAG_DEAMIDATION_PRONE.to_string());
    }
    if bits & F_EXPHY != 0 {
        out.push(FLAG_EXPOSED_HYDROPHOBE.to_string());
    }
    if bits & F_SBL != 0 {
        out.push(FLAG_SALT_BRIDGE_LOSS.to_string());
    }
    if bits & F_FRUST != 0 {
        out.push(FLAG_ELECTROSTATIC_FRUSTRATION_HOTSPOT.to_string());
    }
    out
}
