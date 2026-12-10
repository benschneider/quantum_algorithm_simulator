use quantsim_core::{
    circuit::{CircuitSection, QubitLayout},
    core::gates::Gate,
    mps_ladder::CutOrder,
};

#[derive(Debug, PartialEq, Eq, Clone, Copy)]
pub(crate) enum ResultsView {
    Waveform,
    Overview,
    EntanglementCut,
}

#[derive(Debug)]
pub(crate) struct QftDraft {
    pub first_wire: usize,
    pub width: usize,
    pub after_step: usize,
}

#[derive(Debug)]
pub(crate) struct ReversibleDraft {
    pub first_wire: usize,
    pub width: usize,
    pub after_step: usize,
    pub xor_target: bool,
    pub rows: Vec<usize>,
}

#[derive(Debug)]
pub struct SectionDraft {
    pub original_start: Option<usize>,
    pub section: CircuitSection,
    pub error: Option<String>,
}

impl SectionDraft {
    pub fn new(step: usize, existing: Option<&CircuitSection>) -> Self {
        Self {
            original_start: existing.map(|section| section.start),
            section: existing.cloned().unwrap_or_else(|| CircuitSection {
                automatic: false,
                start: step,
                end: step,
                label: String::new(),
                description: String::new(),
            }),
            error: None,
        }
    }
}

/// Represents the selected tab in the left panel.
#[derive(PartialEq, Eq, Clone, Copy, Debug)]
pub enum LeftPanelTab {
    GatePalette,
}

/// Represents the selected tab in the central panel.
#[derive(PartialEq, Eq, Clone, Copy, Debug)]
pub enum CentralPanelTab {
    Molecule,
    Circuit,
    Layout,
    JsonEditor,
}

#[derive(Debug, PartialEq, Eq, Clone, Copy)]
pub enum LayoutView {
    Plane,
    Stack,
    Follow,
    Orbitals,
}

#[derive(Debug, Clone, Copy)]
pub struct StackCamera {
    /// Horizontal rotation and elevation in degrees.
    pub yaw: f32,
    pub pitch: f32,
}

impl Default for StackCamera {
    fn default() -> Self {
        Self {
            yaw: -32.0,
            pitch: 18.0,
        }
    }
}

/// Represents the selected tab in the info panel.
#[derive(PartialEq, Eq, Clone, Copy, Debug)]
pub enum InfoPanelTab {
    GateReference,
}

/// Represents the current step in the tutorial.
#[derive(PartialEq, Eq, Clone, Copy, Debug)]
pub enum TutorialStep {
    TutorialIntro,
    TemplateGuide,
    SingleQubitGatesEntangledStates,
    SingleQubitGatesIntroduction,
    MultiQubitGates,
    Measurements,
    CustomGates,
    InitialStates,
    Simulations,
    Analytics,
    ErrorCorrection,
    Conclusion,
}

/// Represents the current step in the welcome screen.
#[derive(PartialEq, Eq, Clone, Debug)]
pub enum WelcomeStep {
    Welcome,
    License,
    TutorialOffer,
}

/// Represents the current placement mode for gates on the circuit grid.
#[derive(PartialEq, Eq, Clone, Debug, Default)]
pub enum PlacementMode {
    #[default]
    Idle,
    Placing,
    Moving,
    PendingPlacement {
        qubits: Vec<usize>,
        col: usize,
    },
}

/// Represents an item being dragged on the circuit grid.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum DraggedItem {
    Gate(Gate),
    GridGate(usize, usize),
}

use nalgebra::{Complex, DMatrix};

/// The `UIState` struct contains all the state related to the user interface.
/// This includes the state of the various panels, windows, and editors, as
/// well as any other UI-specific state.
///
/// This struct is used by the UI components to render themselves, and it is
/// updated by the message handlers in response to user actions.
#[derive(Debug)]
pub struct UIState {
    pub(crate) experiment: Option<crate::components::molecule::EditorExperiment>,
    pub(crate) molecule: crate::components::molecule::Lesson,
    pub placement_mode: PlacementMode,
    pub active_left_tab: LeftPanelTab,
    pub active_central_tab: CentralPanelTab,
    pub active_info_tab: InfoPanelTab,
    pub active_tutorial_step: TutorialStep,
    pub tutorial_cache: egui_commonmark::CommonMarkCache,
    pub active_welcome_step: WelcomeStep,
    pub selected_gate: Option<Gate>,
    pub selected_gate_for_editing: Option<(usize, usize)>,
    pub palette_gate_for_editing: Option<Gate>,
    pub circuit_json_string: String,
    pub bloch_sphere_animation_time: f64,
    pub bloch_sphere: crate::components::bloch_sphere_view::BlochSphere,
    pub show_initial_state_editor: bool,
    pub(crate) catalyst_challenge: crate::components::catalyst_challenge::ChallengeWindow,
    pub(crate) mps_ladder: crate::components::mps_ladder::LadderWindow,
    pub show_gate_editor_window: bool,
    pub show_results_window: bool,
    pub inspector_floating: bool,
    pub grouped_buffer_limit_mib: Option<u64>,
    pub walkthrough_budget_bytes: Option<u64>,
    /// A lesson can supply its own budget until the editor loads another circuit.
    /// Some(None) means the student explicitly disabled it for this circuit.
    pub(crate) lesson_walkthrough_budget_bytes: Option<Option<u64>>,
    pub(crate) results_view: ResultsView,
    pub(crate) cut_order: CutOrder,
    pub(crate) cut_left_sites: Option<usize>,
    pub show_info_window: bool,
    pub show_about_window: bool,
    pub show_tutorial_window: bool,
    pub show_welcome_screen: bool,
    pub current_timestep: usize,
    pub(crate) next_playback_step_at: Option<f64>,
    pub selected_layout_wire: Option<usize>,
    pub layout_view: LayoutView,
    pub stack_camera: StackCamera,
    pub layout_draft: Option<QubitLayout>,
    pub section_editor: Option<SectionDraft>,
    pub(crate) qft_draft: Option<QftDraft>,
    pub(crate) reversible_draft: Option<ReversibleDraft>,
    pub gate_editor_matrix: DMatrix<Complex<f32>>,
    pub is_unitary: bool,
    pub unitarity_error: f32,
    pub error_message: Option<String>,
}

impl UIState {
    pub(crate) fn open_experiments(&mut self) {
        self.active_central_tab = CentralPanelTab::Molecule;
        self.next_playback_step_at = None;
        self.show_results_window = false;
    }

    pub(crate) fn active_walkthrough_budget_bytes(&self) -> Option<u64> {
        self.lesson_walkthrough_budget_bytes
            .unwrap_or(self.walkthrough_budget_bytes)
    }

    pub(crate) fn set_active_walkthrough_budget_bytes(&mut self, value: Option<u64>) {
        *self
            .lesson_walkthrough_budget_bytes
            .as_mut()
            .unwrap_or(&mut self.walkthrough_budget_bytes) = value;
    }

    pub(crate) fn clear_experiment_context(&mut self) {
        self.experiment = None;
        if self.layout_view == LayoutView::Orbitals {
            self.layout_view = LayoutView::Plane;
        }
    }
}

impl Default for UIState {
    fn default() -> Self {
        Self {
            placement_mode: PlacementMode::Idle,
            active_left_tab: LeftPanelTab::GatePalette,
            active_central_tab: CentralPanelTab::Circuit,
            experiment: None,
            molecule: Default::default(),
            active_info_tab: InfoPanelTab::GateReference,
            active_tutorial_step: TutorialStep::TutorialIntro,
            tutorial_cache: Default::default(),
            active_welcome_step: WelcomeStep::Welcome,
            selected_gate: None,
            selected_gate_for_editing: None,
            palette_gate_for_editing: None,
            circuit_json_string: String::new(),
            bloch_sphere_animation_time: 0.0,
            bloch_sphere: crate::components::bloch_sphere_view::BlochSphere::new(),
            show_initial_state_editor: false,
            catalyst_challenge: Default::default(),
            mps_ladder: Default::default(),
            show_gate_editor_window: false,
            show_results_window: false,
            inspector_floating: false,
            grouped_buffer_limit_mib: None,
            walkthrough_budget_bytes: None,
            lesson_walkthrough_budget_bytes: None,
            results_view: ResultsView::Waveform,
            cut_order: CutOrder::WireOrder,
            cut_left_sites: None,
            show_info_window: false,
            show_about_window: false,
            show_tutorial_window: false,
            show_welcome_screen: true,
            current_timestep: 0,
            next_playback_step_at: None,
            selected_layout_wire: None,
            layout_view: LayoutView::Plane,
            stack_camera: StackCamera::default(),
            layout_draft: None,
            section_editor: None,
            qft_draft: None,
            reversible_draft: None,
            gate_editor_matrix: DMatrix::from_element(0, 0, Complex::new(0.0, 0.0)),
            is_unitary: true,
            unitarity_error: 0.0,
            error_message: None,
        }
    }
}
