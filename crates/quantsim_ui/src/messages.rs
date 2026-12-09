use quantsim_core::{circuit::QubitRole, core::gates::Gate};

#[derive(Debug, Clone)]
pub enum Message {
    // Top Panel Messages
    LoadTemplate(String),
    SaveCircuit,
    NewCircuit,
    RunSimulation,
    /// Maximum live grouped dense-factor buffers in MiB for subsequent runs.
    SetGroupedBufferLimit(Option<u64>),
    /// Maximum modeled state-vector workspace per component during a marginal walkthrough.
    SetWalkthroughBudgetKiB(Option<u64>),
    TogglePlayback(f64),

    // Circuit Control Messages
    ChangeQubits(usize),
    SetQubitRole {
        row: usize,
        role: Option<QubitRole>,
    },
    ChangeTimesteps(usize),
    SaveSection,
    SaveLayout,
    DeleteSection,
    CircuitDimensionsChanged {
        num_qubits: usize,
        num_timesteps: usize,
    },

    // Gate Palette Messages
    SelectGate(Gate),
    OpenGateEditor(Gate),

    // Circuit Grid Messages
    /// Toggle a display-only range of inclusive, one-based steps.
    ToggleCircuitFold { start: usize, end: usize },
    InsertReversibleFunction {
        after_step: usize,
        wires: Vec<u32>,
        outputs: Vec<usize>,
    },
    ExpandReversibleFunction { row: usize, column: usize },
    ExpandModularBlock {
        column: usize,
    },
    InsertQft {
        after_step: usize,
        first_wire: usize,
        width: usize,
    },
    PlaceGate(Gate, usize, usize),
    PlaceMultiQubitGate(Gate, Vec<usize>, usize),
    MoveGate(usize, usize, usize, usize),
    DeleteGate(usize, usize),
    SelectGateForEditing(usize, usize),

    // Info Panel Messages
    UpdateGateAngle(f64),
    SwapControlAndTarget,

    // Custom Gate Definition Editor Messages
    OpenCustomGateEditor(Gate),
    UpdateCustomGateEditorValue {
        row: usize,
        col: usize,
        real: String,
        imag: String,
    },
    MakeCustomGateMatrixUnitary,
    SaveCustomGateMatrix,
    CloseCustomGateEditor,

    // JSON Editor Messages
    UpdateJsonFromCircuit,
    UpdateCircuitFromJson(String),
    EditWaterCircuit,
    EditMoleculeCircuit,
    CopyJsonToClipboard,
    FormatJson,
    ToggleInfoWindow,
    ToggleAboutWindow,
    ToggleTutorialWindow,
    SelectTimestep(usize),
    /// Read a circuit checkpoint without opening or closing the Results window.
    ReadInspectorStep(usize),
    InspectLayoutSite {
        wire: usize,
        step: usize,
    },

    // Initial State Editor Messages
    ToggleInitialStateEditor,
    ApplyInitialStateFromEditor(Vec<nalgebra::Complex<f64>>),
    ResetInitialState,
    InitialStateEditorPageChanged(usize),
    SimulationResultsPageChanged(usize),
}
