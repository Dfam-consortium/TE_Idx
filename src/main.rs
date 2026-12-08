use anyhow::{bail, Result};
use clap::builder::PossibleValuesParser;
use clap::{Parser, Subcommand};
use std::path::Path;
use std::process::ExitCode;
use te_idx::{DATA_DIR, EXPORT_DIR, INDEX_DATA_TYPES, JSON_DATA_TYPES};

#[derive(Parser)]
#[command(author, version, about)]
pub struct Cli {
    /// Name of assembly folder, default is /usr/local/Dfam-warehouse/releases/annotation
    #[clap(short, long, verbatim_doc_comment)]
    pub data_dir: Option<String>,

    /// Name of export folder, default is /usr/local/Dfam-warehouse/releases/annotation_exports
    #[clap(short, long, verbatim_doc_comment)]
    pub exp_dir: Option<String>,

    /// Name of assembly/assembly folder
    #[arg(short, long, verbatim_doc_comment)]
    assembly: String,

    #[command(subcommand)]
    pub command: Option<Commands>,
}

#[derive(Subcommand)]
pub enum Commands {
    /// Search one family's file (one sequence's, for masks) for matches in a specified column
    BgzfFilter {
        /// Type of data to be indexed/searched
        #[arg(short, long, verbatim_doc_comment)]
        #[clap(value_parser = PossibleValuesParser::new(INDEX_DATA_TYPES), required(true))]
        data_type: String,
        /// Family accession; for masks, the sequence name
        #[arg(long, short, verbatim_doc_comment)]
        fam: String,
        /// Column number to be searched. 1-indexed
        #[arg(long, short, verbatim_doc_comment)]
        position: usize,
        /// Term to be searched for. If absent, all rows will be returned
        #[arg(long, short, verbatim_doc_comment)]
        term: Option<String>,
        /// Path to file to save filtered data. Should end in .bed.bgz
        #[arg(long, short, verbatim_doc_comment)]
        outfile: Option<String>,
        /// Flag to reformat the feilds to match Dfam.org download file format
        #[arg(long, short, verbatim_doc_comment)]
        web_fmt: bool,
    },
    /// Build the file that answers region queries across families
    BuildIdx {
        /// Type of data to be indexed/searched
        #[arg(short, long, verbatim_doc_comment)]
        #[clap(value_parser = PossibleValuesParser::new(INDEX_DATA_TYPES), required(true))]
        data_type: String,
    },
    /// Split a TSV export into one BPAF file per accession
    PrepBeds {
        /// Input file from buildFullRegion.py. Should be in accession order
        #[arg(short, long, verbatim_doc_comment)]
        in_tsv: String,
        /// Type of data to be prepped
        #[arg(short, long, verbatim_doc_comment)]
        #[clap(value_parser = PossibleValuesParser::new(INDEX_DATA_TYPES), required(true))]
        data_type: String,
    },
    /// Given an assembly name, check for and process all present exports
    PrepareAssembly {},
    /// Search the index for all hits within a range
    IdxQuery {
        /// Type of data to be searched
        #[arg(short, long, verbatim_doc_comment)]
        #[clap(value_parser = PossibleValuesParser::new(INDEX_DATA_TYPES), required(true))]
        data_type: String,
        /// chromosome number/accession
        #[arg(short, long, verbatim_doc_comment)]
        chrom: String,
        /// start position
        #[arg(short, long, verbatim_doc_comment)]
        start: u64,
        /// end position
        #[arg(short, long, verbatim_doc_comment)]
        end: u64,
        /// Optional: Only return hits matching accession
        #[arg(short, long, verbatim_doc_comment)]
        family: Option<String>,
        /// Only return NRPH hits
        #[arg(short, long, verbatim_doc_comment)]
        nrph: bool,
    },
    /// Retrieve information from a processed JSON file
    JsonQuery {
        /// Type of data to be searched
        #[arg(short, long, verbatim_doc_comment)]
        #[clap(value_parser = PossibleValuesParser::new(JSON_DATA_TYPES), required(true))]
        data_type: String,
        /// Key value to search by
        #[arg(short, long, verbatim_doc_comment)]
        key: String,
        /// Target Attribute to return
        #[arg(short, long, verbatim_doc_comment)]
        target: Option<String>,
    },
    /// Read all or NRPH only family annotations for an assembly
    ReadFamilyAssemblyAnnotations {
        /// Family Accession
        #[arg(short, long, verbatim_doc_comment)]
        id: String,
        /// Only Return NRPH hits
        #[arg(short, long, verbatim_doc_comment)]
        nrph: bool,
        /// Optional: Output file
        #[arg(long, short)]
        outfile: Option<String>,
    },
    /// Display information about the given assembly
    MetaData {
        /// Show Summary Stats
        #[arg(long, short)]
        summary: bool,
        /// Show Annotated Files
        #[arg(long, short)]
        annotations: bool,
        /// Show Benchmark Files
        #[arg(long, short)]
        benchmarks: bool,
        /// Show Short Repeat Files
        #[arg(long, short)]
        masks: bool,
        /// Show Chromosome IDs
        #[arg(long, short)]
        chromosomes: bool,
    },
    /// Outputs all annotations in assembly in filter format. Essentailly the source TSV
    AllAnnotations {
        /// Path to file to save filtered data. Should end in .bed.bgz
        #[arg(long, short, verbatim_doc_comment)]
        outfile: Option<String>,
    },
}

fn run(cli: Cli) -> Result<()> {
    let data_dir = cli.data_dir.unwrap_or_else(|| DATA_DIR.to_string());
    let export_dir = cli.exp_dir.unwrap_or_else(|| EXPORT_DIR.to_string());
    let (data_dir, export_dir) = (Path::new(&data_dir), Path::new(&export_dir));
    let assembly = cli.assembly.as_str();
    if !data_dir.exists() {
        bail!(
            "Data Directory \"{}\" Does Not Exist. A data path must be supplied if not run on dfam",
            data_dir.display()
        );
    }

    match cli.command {
        Some(Commands::BgzfFilter {
            data_type,
            fam,
            position,
            term,
            outfile,
            web_fmt,
        }) => te_idx::bgzf_filter(
            assembly,
            &data_type,
            &fam,
            position,
            term.as_deref(),
            outfile.as_deref(),
            web_fmt,
            data_dir,
        ),
        Some(Commands::BuildIdx { data_type }) => te_idx::build_idx(assembly, &data_type, data_dir),
        Some(Commands::PrepBeds { in_tsv, data_type }) => {
            te_idx::prep_beds(assembly, &in_tsv, &data_type, data_dir)?;
            println!("Bed Files Created - {data_type}");
            Ok(())
        }
        Some(Commands::IdxQuery {
            data_type,
            chrom,
            start,
            end,
            family,
            nrph,
        }) => {
            let json = te_idx::idx_query(
                assembly,
                &data_type,
                &chrom,
                start,
                end,
                family.as_deref(),
                nrph,
                data_dir,
            )?;
            println!("{json}");
            Ok(())
        }
        Some(Commands::JsonQuery {
            data_type,
            key,
            target,
        }) => {
            let answer =
                te_idx::json_query(assembly, &data_type, &key, target.as_deref(), data_dir)?;
            println!("{answer}");
            Ok(())
        }
        Some(Commands::ReadFamilyAssemblyAnnotations { id, nrph, outfile }) => {
            te_idx::read_family_assembly_annotations(
                &id,
                assembly,
                nrph,
                outfile.as_deref(),
                data_dir,
            )
        }
        Some(Commands::PrepareAssembly {}) => {
            if !export_dir.exists() {
                bail!(
                    "Export Directory \"{}\" Does Not Exist. An export path must be supplied if not run on dfam",
                    export_dir.display()
                );
            }
            te_idx::prepare_assembly(assembly, data_dir, export_dir)
        }
        Some(Commands::MetaData {
            summary,
            annotations,
            benchmarks,
            masks,
            chromosomes,
        }) => te_idx::assembly_data(
            assembly,
            data_dir,
            summary,
            annotations,
            benchmarks,
            masks,
            chromosomes,
        ),
        Some(Commands::AllAnnotations { outfile }) => {
            te_idx::all_annotations(assembly, outfile.as_deref(), data_dir)
        }
        None => Ok(()),
    }
}

fn main() -> ExitCode {
    match run(Cli::parse()) {
        Ok(()) => ExitCode::SUCCESS,
        Err(e) => {
            eprintln!("Error: {e:#}");
            ExitCode::FAILURE
        }
    }
}
