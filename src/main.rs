//! Run a holdmydewar calculation with JSON input and output.
use anyhow::{bail, ensure, Context, Result};
use holdmydewar::{
    query::{FieldQuery, MaterialQuery, Transient},
    Network,
};
use rayon::prelude::*;
use serde::{de::DeserializeOwned, Deserialize, Serialize};
use std::io::{self, Read, Write};
use std::path::Path;
use std::process::ExitCode;

const USAGE: &str = "holdmydewar  |  I can get another kelvin out of this.

Usage: holdmydewar COMMAND [FILE|-]
       holdmydewar --version

Thermal networks
  solve          Calculate temperatures and heat loads at steady state.
  material       Calculate thermal conductivity and its integral.
  transient      Calculate the temperature at each time step.

Parameter studies
  batch          Solve a list of networks in input order.
  sweep          Vary model inputs and report each solution or error.
  uncertainty    Calculate distributions of results and check limits.

Solids and joints
  reduce         Convert a mesh to a solid for a thermal network.
  field          Calculate vertex temperatures and heat flux.
  surfaces       Extract triangles from named surface patches.
  contacts       Calculate joint heat flow and report mesh convergence.

Radiation
  windows        List the sampling windows in a scene.
  trace          Calculate the radiation load on one receiver.
  exchange       Calculate radiation between pairs of isothermal nodes.
  coupled        Solve for radiation and local surface temperatures.
  coupled-batch  Compare thermal models for the same optical geometry.

Input and output
  To read JSON from standard input, use - in place of FILE.
  holdmydewar writes JSON to standard output and errors to standard error.
  Use RAYON_NUM_THREADS to set the number of worker threads.

Exit codes
  0  Command complete. For sweep and uncertainty, examine failed and nominal.
  1  Input or calculation error.
  2  Study stopped before convergence. Examine stop_reason in the report.

Example
  holdmydewar solve examples/conduction.json";

fn parse<T: DeserializeOwned>(input: &[u8]) -> Result<T> {
    serde_json::from_slice(input).context("invalid input")
}

fn write<T: Serialize>(result: &T) -> Result<()> {
    let mut out = io::BufWriter::new(io::stdout().lock());
    serde_json::to_writer_pretty(&mut out, result)?;
    writeln!(out)?;
    out.flush()?;
    Ok(())
}

fn run() -> Result<ExitCode> {
    let mut args = std::env::args_os().skip(1);
    let command = args.next().unwrap_or_else(|| "help".into());
    let cmd = command.to_str().context("invalid command name")?;
    if matches!(cmd, "help" | "-h" | "--help") {
        println!("{USAGE}");
        return Ok(ExitCode::SUCCESS);
    }
    match cmd {
        "--version" | "-V" => {
            ensure!(args.next().is_none(), "{USAGE}");
            println!("holdmydewar {}", env!("CARGO_PKG_VERSION"));
            return Ok(ExitCode::SUCCESS);
        }
        "solve" | "transient" | "batch" | "trace" | "exchange" | "reduce" | "field"
        | "material" | "surfaces" | "sweep" | "windows" | "contacts" | "coupled"
        | "coupled-batch" | "uncertainty" => (),
        _ => bail!("unknown command '{cmd}'\n{USAGE}"),
    }
    let path = args.next().unwrap_or_else(|| "-".into());
    ensure!(args.next().is_none(), "{USAGE}");
    let mut input = Vec::new();
    if path == "-" {
        io::stdin().read_to_end(&mut input)?;
    } else {
        input = std::fs::read(&path)
            .with_context(|| format!("reading {}", Path::new(&path).display()))?;
    }
    let base = Path::new(&path).parent().unwrap_or_else(|| Path::new("."));
    match cmd {
        "uncertainty" => write(&parse::<holdmydewar::uncertainty::Study>(&input)?.run_in(base)?),
        "trace" | "exchange" | "windows" => {
            if cmd == "windows" {
                // Select the same strict scene schema as the transport
                // command, without materializing large triangle arrays twice.
                #[derive(Deserialize)]
                struct SceneKind {
                    probe: Option<serde::de::IgnoredAny>,
                }
                if parse::<SceneKind>(&input)?.probe.is_some() {
                    write(&parse::<holdmydewar::rays::Trace>(&input)?.windows_in(base)?)
                } else {
                    write(&parse::<holdmydewar::rays::Exchange>(&input)?.windows_in(base)?)
                }
            } else if cmd == "trace" {
                write(&parse::<holdmydewar::rays::Trace>(&input)?.run_in(base)?)
            } else {
                write(&parse::<holdmydewar::rays::Exchange>(&input)?.run_in(base)?)
            }
        }
        "reduce" => write(&parse::<holdmydewar::mesh::Mesh>(&input)?.reduce()?),
        "coupled-batch" => {
            #[derive(Deserialize)]
            #[serde(deny_unknown_fields)]
            struct Cases {
                study: holdmydewar::coupled::Study,
                cases: Vec<holdmydewar::coupled::Case>,
            }
            let input = parse::<Cases>(&input)?;
            ensure!(!input.cases.is_empty(), "empty coupled case list");
            let mut prepared = input.study.prepare_in(base)?;
            let reports = input
                .cases
                .iter()
                .enumerate()
                .map(|(i, case)| {
                    prepared
                        .run(case)
                        .with_context(|| format!("coupled case {i}"))
                })
                .collect::<Result<Vec<_>>>()?;
            write(&reports)?;
            for (i, r) in reports.iter().enumerate() {
                if let Err(e) = r.require_converged() {
                    eprintln!("holdmydewar: case {i}: {e}");
                    return Ok(ExitCode::from(2));
                }
            }
            Ok(())
        }
        "coupled" => {
            let report = parse::<holdmydewar::coupled::Study>(&input)?.run_in(base)?;
            write(&report)?;
            if let Err(e) = report.require_converged() {
                eprintln!("holdmydewar: {e}");
                return Ok(ExitCode::from(2));
            }
            Ok(())
        }
        "contacts" => {
            let report = parse::<holdmydewar::contact::Study>(&input)?.run()?;
            write(&report)?;
            if let Err(e) = report.require_converged() {
                eprintln!("holdmydewar: {e}");
                return Ok(ExitCode::from(2));
            }
            Ok(())
        }
        "surfaces" => write(&parse::<holdmydewar::mesh::Mesh>(&input)?.surface_geometries()?),
        "field" => write(&parse::<FieldQuery>(&input)?.run()?),
        "solve" => write(&parse::<Network>(&input)?.solve()?),
        "sweep" => write(&parse::<holdmydewar::sweep::Sweep>(&input)?.run()?),
        "material" => write(&parse::<MaterialQuery>(&input)?.sample()?),
        "transient" => write(&parse::<Transient>(&input)?.run()?),
        "batch" => {
            let nets: Vec<Network> = parse(&input)?;
            let results = nets
                .par_iter()
                .enumerate()
                .map(|(i, n)| n.solve().with_context(|| format!("case {i}")))
                .collect::<Result<Vec<_>>>()?;
            write(&results)
        }
        _ => unreachable!("checked command"),
    }?;
    Ok(ExitCode::SUCCESS)
}

fn main() -> ExitCode {
    match run() {
        Ok(code) => code,
        Err(e) => {
            eprintln!("holdmydewar: {e:#}");
            ExitCode::FAILURE
        }
    }
}
