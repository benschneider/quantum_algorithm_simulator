use quantsim_core::{circuit::QubitRole, core::gates::Gate};

#[derive(Debug, Clone)]
pub enum Message {
    // Top Panel Messages
    LoadTemplate(String),
    SaveCircuit,
    NewCircuit,
    RunSimulation,
    /// Search further for exact single-wire probabilities at the selected step.
    ResolveMissingWires,
    StopResolvingWires,
    /// Maximum live grouped dense-factor buffers in MiB for subsequent runs.
    SetGroupedBufferLimit(Option<u64>),
    /// Maximum numerical workspace per connected group during a marginal walkthrough.
    SetWalkthroughBudgetBytes(Option<u64>),
    /// Equivalent to setting a byte budget in multiples of 1024.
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
    ToggleMolecularGateGroup { first: usize, last: usize },
    InsertReversibleFunction {
        after_step: usize,
        wires: Vec<u32>,
        outputs: Vec<usize>,
    },
    ExpandReversibleFunction { row: usize, column: usize },
    ExpandMolecularEvolution { row: usize, column: usize },
    CancelMolecularExpansion,
    #[cfg(not(target_arch = "wasm32"))]
    InspectMolecularHistory(usize),
    #[cfg(not(target_arch = "wasm32"))]
    ReturnToMolecularRun,
    #[cfg(not(target_arch = "wasm32"))]
    RestoreMolecularInput,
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
    UpdateGateParameter(usize, f64),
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
