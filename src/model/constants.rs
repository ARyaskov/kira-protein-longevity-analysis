pub const CONTACT_CUTOFF: f32 = 8.0;
pub const EXPOSURE_CUTOFF: f32 = 12.0;
pub const ELECTROSTATIC_CUTOFF: f32 = 10.0;
pub const SALT_BRIDGE_CUTOFF: f32 = 5.0;

pub const EXPOSED_THRESHOLD: f32 = 0.65;
pub const BURIED_THRESHOLD: f32 = 0.35;

pub const PACKING_K: f32 = 0.12;
pub const NEIGHBOR_NORM: f32 = 26.0;

pub const TURN_T0: f32 = 1.9;
pub const TURN_T1: f32 = 2.6;
pub const CONTACT_LOW: u16 = 3;
pub const LOOP_LEN_PENALTY: usize = 4;

pub const FRUSTRATION_THRESHOLD: f32 = 0.6;
pub const CONTACT_HIGH: u16 = 12;

pub const ROS_LOW_SCALE: f32 = 0.5;
pub const ROS_NORMAL_SCALE: f32 = 1.0;
pub const ROS_HIGH_SCALE: f32 = 1.5;

pub const TEMP_SCALE: f32 = 0.1;

pub const WEIGHT_PACKING: f32 = 0.25;
pub const WEIGHT_EXPOSED: f32 = 0.15;
pub const WEIGHT_STRAIN: f32 = 0.15;
pub const WEIGHT_PH: f32 = 0.25;
pub const WEIGHT_ROS: f32 = 0.1;
pub const WEIGHT_TEMP: f32 = 0.1;

pub const HOTSPOT_THRESHOLD: f32 = 0.7;
pub const HOTSPOT_TOPK: usize = 20;
