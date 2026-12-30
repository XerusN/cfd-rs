use std::path::Path;

// #[path = "poisson/test_1"]
// mod test
mod poisson;

fn examples_default_logger(
    log_path: &Path,
    level: log::LevelFilter,
) -> Result<(), fern::InitError> {
    fern::Dispatch::new()
        .format(|out, message, record| {
            out.finish(format_args!(
                "[{} {}] {}",
                record.level(),
                record.target(),
                message
            ))
        })
        .level(log::LevelFilter::Warn)
        .level_for("cfd_rs", level)
        .level_for("cfd_rs_core", level)
        .level_for("cfd_rs_utils", level)
        .level_for("cfd_rs_mesh", level)
        .level_for("nalgebra_sparse_linalg", level)
        // .chain(std::io::stdout())
        .chain(
            std::fs::OpenOptions::new()
                .write(true)
                .create(true)
                .truncate(true)
                .open(log_path)?,
        )
        .apply()?;
    Ok(())
}

fn main() {}
