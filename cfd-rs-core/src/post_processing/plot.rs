use paraviz::prelude::*;
use std::{
    cell::{Ref, RefCell},
    fs::{create_dir, remove_file},
    io,
    path::{Path, PathBuf},
};

use cfd_rs_utils::{
    control::{Frequency, OutputControl},
    mesh::assembled_mesh::{Mesh, MeshCore},
};
use log::debug;

use crate::{
    finite_volume::{
        equation::variables::{ControlVolumeType, Variable},
        fields::Field,
        solvers::SolverCore,
    },
    post_processing::grid::{export_cell_centered, VariablesExtracted},
};

#[derive(Debug, Clone, PartialEq)]
pub enum PlotPostprocType {
    Plane2D(Plane2DConfig),
    // add None, lines, planes, ...?
}

#[derive(Debug, Clone, PartialEq)]
pub enum Limits {
    None,
    Scalar(),
}

#[derive(Debug, Clone, PartialEq)]
pub struct PlotPostprocConfig {
    name: String,
    postproc_type: PlotPostprocType,
    directory: PathBuf,
    variables: VariablesExtracted,
    output_control: OutputControl,
    export_count: RefCell<Option<usize>>,
    last_export_step: RefCell<Option<usize>>,
    last_export_time: RefCell<Option<f64>>,
    var_limits: Option<()>,
}

#[derive(Clone, PartialEq, Debug, Default)]
pub struct Plane2DConfig {
    pub x_limits: (Option<f64>, Option<f64>),
    pub y_limits: (Option<f64>, Option<f64>),
}

impl PlotPostprocConfig {
    pub fn new(
        name: String,
        postproc_type: PlotPostprocType,
        directory: PathBuf,
        variables: VariablesExtracted,
        output_control: OutputControl,
        var_limits: Option<()>,
    ) -> Self {
        if let Some(_) = var_limits {
            todo!("Implement var limits in plots, find an appropriate structure to be able to declare limits for variables extracted and for vec magnitude/directions");
        }

        Self {
            name,
            postproc_type,
            directory,
            export_count: RefCell::new(None),
            variables,
            output_control,
            last_export_step: RefCell::new(None),
            last_export_time: RefCell::new(None),
            var_limits,
        }
    }

    pub fn name(&self) -> &str {
        &self.name
    }

    pub fn postproc_type(&self) -> &PlotPostprocType {
        &self.postproc_type
    }

    pub fn directory(&self) -> &Path {
        self.directory.as_path()
    }

    pub fn export_count<'a>(&'a self) -> Ref<'a, Option<usize>> {
        self.export_count.borrow()
    }

    pub fn variables(&self) -> &VariablesExtracted {
        &self.variables
    }

    pub fn output_control(&self) -> &OutputControl {
        &self.output_control
    }

    pub fn new_plots<M: MeshCore>(&self, core: &SolverCore<M>) -> io::Result<()> {
        let mut export_count = self.export_count.borrow_mut();
        let count;
        match export_count.as_mut() {
            None => {
                *export_count = Some(0);
                count = 0;
            }
            Some(value) => {
                *value += 1;
                count = *value;
            }
        }
        let mut last_export_time = self.last_export_time.borrow_mut();
        match last_export_time.as_mut() {
            None => {
                *last_export_time = Some(core.time());
            }
            Some(value) => {
                *value = core.time();
            }
        }
        let mut last_export_step = self.last_export_step.borrow_mut();
        match last_export_step.as_mut() {
            None => {
                *last_export_step = Some(core.step());
            }
            Some(value) => {
                *value = core.step();
            }
        }

        let directory = self
            .directory()
            .join(PathBuf::from(format!("{}", &self.name())));
        let result = create_dir(&directory);
        match result {
            Ok(_) => (),
            Err(error) => match error.kind() {
                io::ErrorKind::AlreadyExists => (),
                _ => return Err(error),
            },
        }

        debug!("Output of {:?} in {:?}", self.name(), directory);

        debug!("Output of {:?} in {:?}", self.name(), directory);

        match self.postproc_type() {
            PlotPostprocType::Plane2D(config) => {
                plot_2d(core, self.variables(), None, config, &directory, count)
            }
        }

        Ok(())
    }

    pub fn try_output<M: MeshCore>(&self, core: &SolverCore<M>) -> io::Result<()> {
        let mut export = false;

        if (core.step() == 0) & self.output_control().initial_output() {
            export = true;
            debug!("Initial output")
        }

        if core.is_final_iter() & self.output_control().final_output() {
            export = true;
            debug!("Final output")
        }

        match self.output_control().frequency() {
            Frequency::None => (),
            Frequency::Iteration(it) => match *self.last_export_step.borrow() {
                None => export = true,
                Some(last_step) => {
                    if last_step == core.step() {
                        ()
                    } else if (core.step() - last_step) % it == 0 {
                        export = true;
                        debug!("Frequency output")
                    }
                }
            },
            Frequency::TimeStep(dt) => {
                let quotient = core.time().div_euclid(*dt);
                match *self.last_export_time.borrow() {
                    None => export = true,
                    Some(last_time) => {
                        if last_time == core.time() {
                            ()
                        } else if quotient * dt > last_time {
                            export = true;
                            debug!("Frequency output")
                        }
                    }
                }
            }
        }

        if export {
            self.new_plots(core)
        } else {
            Ok(())
        }
    }
}

fn plot_2d<M: MeshCore>(
    solver_core: &SolverCore<M>,
    vars: &VariablesExtracted,
    limits: Option<()>,
    config: &Plane2DConfig,
    directory: &Path,
    count: usize,
) {
    let output_vars = match vars {
        VariablesExtracted::All => solver_core.fields_list(),
        VariablesExtracted::Some(vars) => {
            let mut temp = vec![];
            for var in solver_core.fields_list() {
                if vars.contains(var) {
                    temp.push(var);
                }
            }
            temp
        }
        VariablesExtracted::None => {
            debug!("No variables for PlotPostprocType::Plane2D");
            vec![]
        }
    };

    let temp_file = directory.join(PathBuf::from(format!("temp_plot_grid.vtu")));
    export_cell_centered(solver_core, &temp_file, vars).unwrap();

    let mut pv = ParaViz::new();
    let source = pv.open(&temp_file).unwrap();
    let bounding_box = solver_core.mesh().bounding_box();
    let height_ratio =
        (bounding_box.1.y - bounding_box.0.y).abs() / (bounding_box.1.x - bounding_box.0.x).abs();
    pv_2d_settings(&mut pv, 1920);
    for var in output_vars {
        let image_path = directory.join(PathBuf::from(format!("{}_{:06}.jpeg", var.name(), count)));
        plot_2d_image(
            &mut pv,
            source,
            var,
            &image_path,
            &(None, None),
            height_ratio,
        );
    }

    remove_file(&temp_file).unwrap();
}

fn pv_2d_settings(pv: &mut ParaViz, width: u32) {
    pv.settings.edl_enabled = true;
    pv.settings.msaa_samples = 4;
    pv.settings.transparent_background = false;
    pv.settings.show_axes_gizmo = true;
    pv.camera_preset(CameraPreset::PosZ).unwrap();
    pv.settings.lighting_enabled = false;
    pv.settings.bg_top = [1.0, 1.0, 1.0];
    pv.settings.bg_bottom = [1.0, 1.0, 1.0];
    pv.camera.zoom(1.4);
    pv.settings.show_scalar_bar = true;

    let scalar_bar = &mut pv.settings.scalar_bar;
    scalar_bar.horizontal = true;
    scalar_bar.pos = Some([0.25, 1.]);
    scalar_bar.size = [width as f32 / 2., 10.];
    scalar_bar.font_scale = 10.;
}

fn plot_2d_image(
    pv: &mut ParaViz,
    source: NodeId,
    var: &Variable,
    image_path: &Path,
    limits: &(Option<f64>, Option<f64>),
    height_ratio: f64,
) {
    let min_max = match var.cvt() {
        ControlVolumeType::Nodes => pv
            .evaluate(source)
            .unwrap()
            .point_data()
            .unwrap()
            .get(var.name())
            .unwrap()
            .range(None),
        ControlVolumeType::Cells => pv
            .evaluate(source)
            .unwrap()
            .cell_data()
            .unwrap()
            .get(var.name())
            .unwrap()
            .range(None),
    };
    let mut limits_l = (0., 0.);
    match limits.0 {
        Some(val) => limits_l.0 = val,
        None => limits_l.0 = min_max.0,
    }
    match limits.1 {
        Some(val) => limits_l.1 = val,
        None => limits_l.1 = min_max.1,
    }

    let display = pv.show(source)
        .representation(Representation::SurfaceWithEdges)
        .colormap(ColorMapPreset::Viridis);
        
    let display = match var.cvt() {
        ControlVolumeType::Cells => display.color_by_cell(var.name()),
        ControlVolumeType::Nodes => display.color_by_point(var.name()),
    };
    
    display.opacity(1.0)
        .scalar_range(limits_l.0, limits_l.1);

    pv.render_png(image_path, 1920, (1920 as f64 * height_ratio) as u32)
        .unwrap();
}
