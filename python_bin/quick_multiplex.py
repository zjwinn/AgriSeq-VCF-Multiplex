#!/usr/bin/env python3
"""
quick_multiplex.py - Helper module for AgriSeq_Merge_Subset_Sort_Quick.sh

Provides high-speed helper routines for:
  1. index-samples   : Discovering raw sample VCFs from zip archives or directory,
                       mapping barcodes to cultivar names, and filtering lines.
  2. prepare-manifest: Validating and sorting canonical 5-column target manifests
                       into user-defined or standard contig order.
  3. project-sample  : Evaluating a single sample's raw VCF against canonical
                       manifest targets and emitting a uniform single-column file.
  4. assemble-matrix : Horizontally pasting sample columns with manifest metadata.
  5. sort-vcf        : Canonical genomic sorting for TASSEL GUI compatibility.
  6. generate-qc     : Computing per-marker call statistics and companion QC TSV.
"""

# Import standard argparse module for command line arguments
import argparse

# Import glob module for directory path wildcard matching
import glob

# Import gzip module for reading and writing compressed BGZF streams
import gzip

# Import os module for filesystem paths and existence checks
import os

# Import re module for natural alphanumeric string splitting and regex matching
import re

# Import sys module for system streams and exit codes
import sys

# Import zipfile module for reading provider zip archives directly
import zipfile


# Define canonical ordered wheat chromosome list (Chr1A through Chr7D)
WHEAT_ORDER = [f"Chr{g}{s}" for g in range(1, 8) for s in ("A", "B", "D")]

# Build dictionary mapping canonical wheat chromosome name to sort rank index
WHEAT_RANK = {c: i for i, c in enumerate(WHEAT_ORDER)}

# Define canonical 17-field Torrent Variant Caller (TVC) FORMAT specification
FULL_FORMAT_KEYS = [
    "GT", "GQ", "DP", "FDP", "RO", "FRO", "AO", "FAO", "AF",
    "SAR", "SAF", "SRF", "SRR", "FSAR", "FSAF", "FSRF", "FSRR",
]

# Define TVC FORMAT keys with VCF Number=A cardinality (one value per ALT allele)
NUMBER_A_FORMAT_KEYS = {"AO", "FAO", "AF", "SAR", "SAF", "FSAR", "FSAF"}


def natural_sort_key(s):
    """Sort key for natural alphanumeric string sorting (e.g. Chr2 before Chr10)."""
    
    # Split string into digit and non-digit tokens and cast numeric tokens to integers
    return [int(text) if text.isdigit() else text.lower() for text in re.split(r"(\d+)", s)]


def load_contig_order(contigs_path):
    """Load ordered contig list from a headless text file (one contig per line)."""
    
    # Check if a contigs file path was provided and exists on disk
    if not contigs_path or not os.path.isfile(contigs_path):
        
        # Return empty list if no valid file was supplied
        return []

    # Initialize list to hold ordered contig names
    contigs = []

    # Open headless contigs file for reading
    with open(contigs_path, "r", encoding="utf-8-sig") as f:
        
        # Iterate through lines in the file
        for line in f:
            
            # Strip whitespace and line breaks
            c = line.strip()
            
            # Add non-empty lines that do not start with comments
            if c and not c.startswith("#"):
                
                # Append contig name to list
                contigs.append(c)

    # Return parsed contigs list
    return contigs


def load_contig_map(map_path):
    """Load two-column contig rename map (<old_contig> <new_contig>) from text file."""
    
    # Initialize dictionary mapping old contig names to output contig names
    contig_map = {}

    # Check if a contig map file path was provided and exists on disk
    if not map_path or not os.path.isfile(map_path):
        
        # Return empty dictionary if no valid file was supplied
        return contig_map

    # Open contig rename map file for reading
    with open(map_path, "r", encoding="utf-8-sig") as f:
        
        # Iterate through each line in the contig map file
        for line in f:
            
            # Strip leading and trailing whitespace
            s = line.strip()
            
            # Skip empty lines and comment/header lines starting with hash mark
            if not s or s.startswith("#"):
                
                # Continue to next line
                continue
            
            # Split line into whitespace- or tab-delimited tokens
            parts = s.split()
            
            # Store mapping when at least two columns are present
            if len(parts) >= 2:
                
                # Map original contig name to designated output contig name
                contig_map[parts[0]] = parts[1]

    # Return parsed contig rename dictionary
    return contig_map


def build_contig_rank(custom_contigs=None, seen_contigs=None):
    """Construct contig rank dictionary mapping contig names to sorting priorities."""
    
    # Check if user provided custom contigs
    if custom_contigs:
        
        # Build dictionary from custom user-supplied contig order
        rank = {c: i for i, c in enumerate(custom_contigs)}
        
        # Return custom rank dictionary and list
        return rank, list(custom_contigs)

    # Check if any seen contigs match canonical wheat chromosomes
    if seen_contigs and any(c in WHEAT_RANK for c in seen_contigs):
        
        # Return default wheat rank dictionary and canonical wheat chromosome list
        return dict(WHEAT_RANK), list(WHEAT_ORDER)

    # Default to empty rank for non-wheat species without custom file
    return {}, []


def trim_minimal(p, r, a):
    """Normalize alleles using minimal parsimony trimming."""
    
    # Convert reference and alternate alleles to uppercase
    r, a = r.upper(), a.upper()

    # Trim matching trailing bases while retaining at least one base
    while len(r) > 1 and len(a) > 1 and r[-1] == a[-1]:
        
        # Remove trailing base from both alleles
        r, a = r[:-1], a[:-1]

    # Trim matching leading bases and increment genomic coordinate
    while len(r) > 1 and len(a) > 1 and r[0] == a[0]:
        
        # Remove leading base from both alleles
        r, a = r[1:], a[1:]
        
        # Increment genomic position by one
        p += 1

    # Return normalized position, reference allele, and alternate allele
    return p, r, a


def sort_key_record(chrom, pos, contig_rank=None):
    """Sort key for genomic records using contig rank and natural sorting."""
    
    # Check if contig rank dictionary was provided and contig exists in rank
    if contig_rank and chrom in contig_rank:
        
        # Return tuple with priority 0, contig rank, position, and chromosome
        return (0, contig_rank[chrom], pos, chrom)

    # Return tuple with priority 1, natural sort key of contig, position, and chromosome
    return (1, natural_sort_key(chrom), pos, chrom)


# ==============================================================================
# Subcommand 1: index-samples
# ==============================================================================
def cmd_index_samples(args):
    
    # Initialize dictionary mapping raw sample barcode IDs to line names
    id_map = {}

    # Check if a sample mapping file was provided and exists on disk
    if args.map_file and os.path.exists(args.map_file):
        
        # Open the sample mapping file for reading (stripping optional UTF-8 BOM)
        with open(args.map_file, "r", encoding="utf-8-sig") as mf:
            
            # Iterate through each line of the mapping file
            for line in mf:
                
                # Strip leading and trailing whitespace
                s = line.strip()
                
                # Check if the line contains non-empty text
                if s:
                    
                    # Split line into whitespace-delimited columns
                    parts = s.split()
                    
                    # Ensure at least two columns exist (raw_id and line_name)
                    if len(parts) >= 2:
                        
                        # Store mapping from raw ID to designated line name
                        id_map[parts[0]] = parts[1]

    # Initialize set of requested line names if filtering is requested
    target_lines = None

    # Check if a lines subset filter file was provided and exists on disk
    if args.lines_file and os.path.exists(args.lines_file):
        
        # Create an empty set for target line names
        target_lines = set()
        
        # Open the lines list file for reading (stripping optional UTF-8 BOM)
        with open(args.lines_file, "r", encoding="utf-8-sig") as lf:
            
            # Iterate through each line of the lines list file
            for line in lf:
                
                # Strip leading and trailing whitespace
                s = line.strip()
                
                # Check if line contains non-empty text
                if s:
                    
                    # Add requested line name to target set
                    target_lines.add(s)

    # Initialize list to hold discovered sample descriptor tuples
    discovered = []

    # Define inner helper function to extract sample barcode ID from VCF header
    def extract_sample_id_from_stream(stream):
        
        # Iterate through header lines of the VCF stream
        for line in stream:
            
            # Check if line is the #CHROM header line
            if line.startswith("#CHROM"):
                
                # Split #CHROM header line into tab-delimited columns
                parts = line.strip().split("\t")
                
                # Ensure the 10th column (sample identifier) is present
                if len(parts) >= 10:
                    
                    # Return sample barcode ID from column 10
                    return parts[9]
                
                # Break loop once #CHROM line has been evaluated
                break
        
        # Return None if no sample ID could be identified
        return None

    # Search for raw single-sample VCFs inside zip archives if zip directory provided
    if args.zip_dir and os.path.isdir(args.zip_dir):
        
        # Iterate through all zip archives recursively in sorted order
        for zf_path in sorted(glob.glob(os.path.join(args.zip_dir, "**", "*.zip"), recursive=True)):
            
            # Wrap archive inspection in exception handling block
            try:
                
                # Open zip archive in read mode
                with zipfile.ZipFile(zf_path, "r") as z:
                    
                    # Iterate through all entries inside current zip archive
                    for entry in sorted(z.namelist()):
                        
                        # Check if entry is a compressed VCF and not an index
                        if entry.endswith(".vcf.gz") and not entry.endswith(".tbi"):
                            
                            # Open inner compressed VCF entry directly from zip
                            with z.open(entry) as raw_file, gzip.open(raw_file, "rt") as gz_file:
                                
                                # Extract sample identifier from VCF header
                                sample_id = extract_sample_id_from_stream(gz_file)
                            
                            # Check if valid sample identifier was extracted
                            if sample_id:
                                
                                # Resolve line name using map file or default to barcode ID
                                line_name = id_map.get(sample_id, sample_id)
                                
                                # Check if sample passes line subset filter criteria
                                if (
                                    target_lines is None
                                    or line_name in target_lines
                                    or sample_id in target_lines
                                ):
                                    
                                    # Append discovered sample descriptor tuple
                                    discovered.append(("ZIP", zf_path, entry, sample_id, line_name))
            
            # Catch exceptions during zip processing and emit warning
            except Exception as e:
                
                # Print warning message to stderr
                sys.stderr.write(f"Warning: Failed reading {zf_path}: {e}\n")

    # Search for pre-extracted raw VCFs if input directory provided
    if args.input_dir and os.path.isdir(args.input_dir):
        
        # Search recursively for all .vcf.gz files in input directory
        for vcf_path in sorted(glob.glob(os.path.join(args.input_dir, "**", "*.vcf.gz"), recursive=True)):
            
            # Skip any index files ending in .tbi
            if vcf_path.endswith(".tbi"):
                
                # Continue to next file
                continue
            
            # Wrap file inspection in exception handling block
            try:
                
                # Open compressed VCF file for text reading
                with gzip.open(vcf_path, "rt") as gz_file:
                    
                    # Extract sample identifier from VCF header
                    sample_id = extract_sample_id_from_stream(gz_file)
                
                # Check if valid sample identifier was extracted
                if sample_id:
                    
                    # Resolve line name using map file or default to barcode ID
                    line_name = id_map.get(sample_id, sample_id)
                    
                    # Check if sample passes line subset filter criteria
                    if (
                        target_lines is None
                        or line_name in target_lines
                        or sample_id in target_lines
                    ):
                        
                        # Append discovered sample descriptor tuple
                        discovered.append(("FILE", vcf_path, "-", sample_id, line_name))
            
            # Catch exceptions during file processing and emit warning
            except Exception as e:
                
                # Print warning message to stderr
                sys.stderr.write(f"Warning: Failed reading {vcf_path}: {e}\n")

    # Initialize set to track line names already registered
    seen_lines = set()

    # Initialize list for deduplicated sample descriptor tuples
    unique_discovered = []

    # Iterate through all discovered sample descriptors
    for item in discovered:
        
        # Extract designated line name
        lname = item[4]
        
        # Check if line name has already been registered
        if lname in seen_lines:
            
            # Emit notice to stderr about duplicate entry
            sys.stderr.write(f"Notice: Duplicate entry for line '{lname}' encountered. Keeping first.\n")
            
            # Skip duplicate entry
            continue
        
        # Register line name as seen
        seen_lines.add(lname)
        
        # Add sample descriptor to unique list
        unique_discovered.append(item)

    # Open output index manifest file for writing
    with open(args.output, "w") as out_f:
        
        # Iterate through unique discovered sample descriptors
        for item in unique_discovered:
            
            # Write tab-delimited descriptor line
            out_f.write("\t".join(item) + "\n")

    # Print summary message indicating number of discovered samples
    print(f"  -> Discovered {len(unique_discovered)} matching samples for multiplexing.")

    # Check if line subset filtering was active
    if target_lines is not None:
        
        # Compute set difference of missing requested lines
        missing = target_lines - seen_lines
        
        # Check if any requested lines were absent from input VCFs
        if missing:
            
            # Print notice regarding missing requested lines
            print(f"  -> Notice: {len(missing)} requested lines absent from input VCFs (e.g. {sorted(list(missing))[:5]}...)")


# ==============================================================================
# Subcommand 2: prepare-manifest
# ==============================================================================
def cmd_prepare_manifest(args):
    
    # Load custom contig ordering from file if provided by user
    custom_contigs = load_contig_order(args.contigs_file) if getattr(args, "contigs_file", None) else []

    # Load optional two-column contig rename map if provided by user
    contig_map = load_contig_map(args.contig_map) if getattr(args, "contig_map", None) else {}

    # Open target manifest file for reading (stripping optional UTF-8 BOM)
    with open(args.manifest, "r", encoding="utf-8-sig") as f:
        
        # Read header line and strip newline characters
        hdr_line = f.readline().rstrip("\r\n")
        
        # Strip comment characters and split header by tabs
        cols = [c.strip("# ") for c in hdr_line.split("\t")]
        
        # Convert all header column names to uppercase
        u_cols = [c.upper() for c in cols]

        # Locate column indexes for required fields with exception handling
        try:
            
            # Identify chromosome column index
            c_idx = u_cols.index("CHROM") if "CHROM" in u_cols else u_cols.index("CHR")
            
            # Identify position column index
            p_idx = u_cols.index("POS")
            
            # Identify marker ID column index
            i_idx = u_cols.index("ID")
            
            # Identify reference allele column index
            r_idx = u_cols.index("REF")
            
            # Identify alternate allele column index
            a_idx = u_cols.index("ALT")
            
        # Catch missing column exception
        except ValueError:
            
            # Print error message with column names found
            sys.stderr.write(f"Error: Manifest must contain #CHROM, POS, ID, REF, ALT. Found: {cols}\n")
            
            # Exit script with error code 1
            exit(1)

        # Initialize list to hold target record tuples
        records = []

        # Initialize set to record unique contig names encountered
        seen_contigs = set()

        # Iterate through data rows in the target manifest
        for line in f:
            
            # Strip trailing newline characters
            s = line.rstrip("\r\n")
            
            # Skip empty lines and comment lines
            if not s or s.startswith("#"):
                
                # Continue to next line
                continue
            
            # Split row into tab-delimited columns
            parts = s.split("\t")
            
            # Ensure line contains enough columns for all required indexes
            if len(parts) <= max(c_idx, p_idx, i_idx, r_idx, a_idx):
                
                # Skip truncated line
                continue
            
            # Extract contig name
            chrom = parts[c_idx].strip()
            
            # Extract genomic coordinate as integer
            pos = int(parts[p_idx].strip())
            
            # Extract marker ID
            mid = parts[i_idx].strip()
            
            # Extract reference allele in uppercase
            ref = parts[r_idx].strip().upper()
            
            # Extract alternate allele in uppercase
            alt = parts[a_idx].strip().upper()
            
            # Append target record tuple
            records.append((chrom, pos, mid, ref, alt))
            
            # Add contig name to seen contigs set
            seen_contigs.add(chrom)

    # Build contig ranking dictionary and primary ordered list based on custom file or detection
    contig_rank, primary_order = build_contig_rank(custom_contigs, seen_contigs)

    # Sort target records using resolved contig rank and natural sorting
    sorted_records = sorted(records, key=lambda r: sort_key_record(r[0], r[1], contig_rank))

    # Open output targets file for writing clean canonical loci
    with open(args.output_targets, "w") as out_t:
        
        # Iterate through sorted target records
        for r in sorted_records:
            
            # Write tab-delimited target record line
            out_t.write(f"{r[0]}\t{r[1]}\t{r[2]}\t{r[3]}\t{r[4]}\n")

    # Resolve output contig names after optional contig remapping while preserving priority order
    mapped_seen_contigs = {contig_map.get(c, c) for c in seen_contigs}

    # Initialize list for deduplicated ordered output contigs
    ordered_contigs = []

    # Initialize set tracking output contigs already added
    added_contigs = set()

    # Map and append primary priority contigs first if present among output contigs
    for c in primary_order:
        
        # Resolve mapped output contig name
        mc = contig_map.get(c, c)
        
        # Add contig once if present in dataset and not already added
        if mc in mapped_seen_contigs and mc not in added_contigs:
            
            # Append output contig name
            ordered_contigs.append(mc)
            
            # Mark output contig as added
            added_contigs.add(mc)

    # Collect and naturally sort any remaining output contigs absent from primary rank
    extra_contigs = sorted([c for c in mapped_seen_contigs if c not in added_contigs], key=natural_sort_key)

    # Append extra naturally sorted contigs to ordered contigs list
    ordered_contigs.extend(extra_contigs)

    # Open output contigs file for writing ordered contig definitions
    with open(args.output_contigs, "w") as out_c:
        
        # Iterate through ordered contig names
        for c in ordered_contigs:
            
            # Write contig name line
            out_c.write(c + "\n")

    # Print status message confirming validated target and contig counts
    if contig_map:
        
        # Count how many manifest contigs were remapped
        remapped_count = sum(1 for c in seen_contigs if c in contig_map and contig_map[c] != c)
        
        # Print status message noting contig remapping
        print(
            f"  -> Validated {len(sorted_records)} canonical manifest targets across {len(seen_contigs)} raw contigs "
            f"({remapped_count} remapped -> {len(ordered_contigs)} output contigs)."
        )
    
    # Handle standard unmapped manifest status message
    else:
        
        # Print standard target and contig count message
        print(f"  -> Validated {len(sorted_records)} canonical manifest targets across {len(ordered_contigs)} contigs.")


# ==============================================================================
# Subcommand 3: project-sample
# ==============================================================================
def cmd_project_sample(args):
    
    # Initialize list to hold target records in exact order
    targets = []

    # Initialize dictionary mapping (chrom, pos) tuples to target indexes
    target_keys = {}

    # Open prepared targets file for reading
    with open(args.targets, "r") as tf:
        
        # Iterate through each canonical target record with line index
        for idx, line in enumerate(tf):
            
            # Parse tab-delimited target fields
            c, p, m, r, a = line.rstrip("\n").split("\t")
            
            # Parse position as integer
            p = int(p)
            
            # Append target record tuple to targets list
            targets.append((c, p, m, r, a))
            
            # Define lookup key tuple
            k = (c, p)
            
            # Initialize candidate list for coordinate if not present
            if k not in target_keys:
                
                # Create empty list for coordinate key
                target_keys[k] = []
            
            # Append target index and allele metadata
            target_keys[k].append((idx, m, r, a))

    # Read raw sample VCF stream from zip entry or gzip file
    if args.source_type == "ZIP":
        
        # Open container zip archive in read mode
        with zipfile.ZipFile(args.container, "r") as z:
            
            # Open inner compressed VCF entry from zip archive
            with z.open(args.inner) as raw, gzip.open(raw, "rt") as gz:
                
                # Read all lines from sample VCF stream
                lines_stream = gz.readlines()

    # Handle standard compressed VCF file input
    else:
        
        # Open compressed VCF file for text reading
        with gzip.open(args.container, "rt") as gz:
            
            # Read all lines from sample VCF stream
            lines_stream = gz.readlines()

    # Initialize dictionary to index sample calls by genomic coordinate
    sample_calls = {}

    # Track default FORMAT subfield count for missing field formatting
    default_fmt_len = 1

    # Iterate through all lines in the sample VCF stream
    for line in lines_stream:
        
        # Skip header lines starting with hash mark
        if line.startswith("#"):
            
            # Continue to next line
            continue
        
        # Split data line into tab-delimited columns
        parts = line.rstrip("\n").split("\t")
        
        # Ensure row contains at least 10 columns
        if len(parts) < 10:
            
            # Continue to next line
            continue
        
        # Extract chromosome name
        c = parts[0]
        
        # Extract genomic coordinate as integer
        p = int(parts[1])
        
        # Extract variant identifier
        vid = parts[2]
        
        # Extract reference allele in uppercase
        ref = parts[3].upper()
        
        # Extract alternate alleles string in uppercase
        alt_s = parts[4].upper()
        
        # Split FORMAT specification string by colons
        fmt = parts[8].split(":")
        
        # Update default FORMAT subfield count
        default_fmt_len = len(fmt)
        
        # Split sample values string by colons
        sample_val = parts[9].split(":")

        # Check INFO column for Torrent Variant Caller (TVC) per-ALT hotspot attributes
        info_str = parts[7]

        # Initialize per-ALT TVC hotspot metadata lists
        opos_list = []

        # Initialize per-ALT TVC hotspot reference allele list
        oref_list = []

        # Initialize per-ALT TVC hotspot alternate allele list
        oalt_list = []

        # Initialize per-ALT TVC hotspot marker ID list
        oid_list = []

        # Parse comma-separated TVC hotspot INFO attributes if present
        if "OPOS=" in info_str:
            
            # Iterate through semicolon-delimited INFO tokens
            for token in info_str.split(";"):
                
                # Parse per-ALT original hotspot positions
                if token.startswith("OPOS="):
                    
                    # Convert each comma-separated position token to integer or None
                    for v in token[5:].split(","):
                        
                        # Safely cast position string to integer
                        try:
                            
                            # Append integer hotspot coordinate
                            opos_list.append(int(v))
                        
                        # Handle non-integer placeholder tokens
                        except ValueError:
                            
                            # Append None placeholder to preserve ALT index alignment
                            opos_list.append(None)
                
                # Parse per-ALT original reference alleles
                elif token.startswith("OREF="):
                    
                    # Split and uppercase comma-separated reference alleles
                    oref_list = [v.upper() for v in token[5:].split(",")]
                
                # Parse per-ALT original alternate alleles
                elif token.startswith("OALT="):
                    
                    # Split and uppercase comma-separated alternate alleles
                    oalt_list = [v.upper() for v in token[5:].split(",")]
                
                # Parse per-ALT original marker IDs
                elif token.startswith("OID="):
                    
                    # Split comma-separated marker IDs
                    oid_list = token[4:].split(",")

        # Construct call entry dictionary
        call_entry = {
            "p": p,
            "vid": vid,
            "ref": ref,
            "alts": alt_s.split(",") if alt_s != "." else [],
            "fmt": fmt,
            "subfields": sample_val,
            "gt": sample_val[0] if sample_val else "./.",
            "opos_list": opos_list,
            "oref_list": oref_list,
            "oalt_list": oalt_list,
            "oid_list": oid_list,
        }

        # Index by nominal coordinate, per-ALT TVC hotspot OPOS, minimal trimmed coordinates, and bounded 5'-span
        coords_to_index = {(c, p)}

        # Add all valid per-ALT TVC hotspot coordinates
        for op in opos_list:
            
            # Index valid integer hotspot coordinate
            if op is not None:
                
                # Add hotspot coordinate tuple
                coords_to_index.add((c, op))

        # Add minimal parsimony trimmed coordinates for each ALT allele
        for alt in call_entry["alts"]:
            
            # Compute trimmed minimal coordinate and alleles
            tp, tr, ta = trim_minimal(p, ref, alt)
            
            # Add trimmed coordinate tuple
            coords_to_index.add((c, tp))

        # Index covered reference positions for multi-base blocks (bounded to avoid huge deletions)
        if 1 < len(ref) <= 200:
            
            # Add each position spanned by the reference allele block
            for span_pos in range(p + 1, p + len(ref)):
                
                # Add spanned coordinate tuple
                coords_to_index.add((c, span_pos))

        # Register call entry under all indexed coordinates
        for k in coords_to_index:
            
            # Initialize candidate list for coordinate if not present
            if k not in sample_calls:
                
                # Create empty candidate list
                sample_calls[k] = []
            
            # Append call entry to coordinate candidate list
            sample_calls[k].append(call_entry)

    # Define missing call representation depending on format mode
    missing_call = "./." + ":." * (len(FULL_FORMAT_KEYS) - 1) if args.full_format else "./."

    # Initialize list to hold output column values for each target
    col_values = []

    # Initialize list to record marker IDs masked due to off-target alleles
    masked_offtarget_ids = []

    # Iterate through each canonical target locus in order
    for t_idx, (c, p, mid, t_ref, t_alt) in enumerate(targets):
        
        # Initialize target match variable
        target_match = None

        # Initialize fallback missing candidate so ./. never shadows a called candidate at same coordinate
        missing_fallback = None

        # Initialize flag tracking whether this locus was masked due to off-target alleles
        was_masked_offtarget = False

        # Check if sample contains any variant calls at this coordinate
        if (c, p) in sample_calls:
            
            # Retrieve candidate calls at this coordinate
            candidates = sample_calls[(c, p)]

            # Iterate through candidate calls
            for cand in candidates:
                
                # Extract candidate reference allele
                cand_ref = cand["ref"]
                
                # Extract candidate alternate alleles list
                alts = cand["alts"]
                
                # Extract candidate raw genotype string
                raw_gt = cand["gt"]

                # Extract per-ALT TVC hotspot metadata lists
                c_opos = cand["opos_list"]

                # Extract per-ALT TVC hotspot reference alleles list
                c_oref = cand["oref_list"]

                # Extract per-ALT TVC hotspot alternate alleles list
                c_oalt = cand["oalt_list"]

                # Check if call is homozygous reference (unphased or phased)
                if raw_gt in ("0/0", "0|0"):
                    
                    # Check if any per-ALT hotspot metadata matches target coordinate and reference allele
                    hotspot_ref_match = any(
                        c_opos[i] == p and c_oref[i] == t_ref
                        for i in range(min(len(c_opos), len(c_oref)))
                    )
                    
                    # Verify reference allele matches target
                    if cand_ref == t_ref or hotspot_ref_match:
                        target_match = ("0/0", cand)
                        break
                    if cand["p"] < p and cand_ref[p - cand["p"]:].startswith(t_ref):
                        target_match = ("0/0", cand)
                        break
                    if alts and trim_minimal(cand["p"], cand_ref, alts[0])[1] == t_ref:
                        target_match = ("0/0", cand)
                        break
                    if trim_minimal(p, cand_ref, t_ref)[1] == t_ref:
                        target_match = ("0/0", cand)
                        break

                # Check if call is uncalled or missing (save as fallback without aborting candidate scan)
                elif raw_gt in ("./.", ".|.", "."):
                    
                    # Store first missing candidate as fallback only
                    if missing_fallback is None:
                        
                        # Record missing candidate fallback
                        missing_fallback = ("./.", cand)
                    
                    # Continue scanning remaining candidates for a valid called record
                    continue

                # Handle alternate allele calls
                else:
                    
                    # Iterate through candidate alternate alleles with index
                    for alt_idx, alt in enumerate(alts, 1):
                        
                        # Compute 0-based index for parallel TVC hotspot arrays
                        h_idx = alt_idx - 1
                        
                        # Check for exact string match with target alleles
                        if cand_ref == t_ref and alt == t_alt:
                            target_match = (f"ALT_{alt_idx}", cand)
                            break
                        
                        # Apply minimal parsimony trimming to candidate alleles
                        tp, tr, ta = trim_minimal(cand["p"], cand_ref, alt)
                        if tp == p and tr == t_ref and ta == t_alt:
                            target_match = (f"ALT_{alt_idx}", cand)
                            break

                        # Check if per-ALT TVC hotspot attributes match canonical target at this exact alt_idx
                        if (
                            h_idx < len(c_opos)
                            and h_idx < len(c_oref)
                            and h_idx < len(c_oalt)
                            and c_opos[h_idx] == p
                            and c_oref[h_idx] == t_ref
                            and c_oalt[h_idx] == t_alt
                        ):
                            target_match = (f"ALT_{alt_idx}", cand)
                            break

                        # Check 5'-anchored block match (TVC MNP / indel anchor trimming)
                        if cand["p"] < p and (cand["p"] + len(cand_ref) - 1) >= p:
                            offset = p - cand["p"]
                            prefix = cand_ref[:offset]
                            rem_ref = cand_ref[offset:]
                            if rem_ref.startswith(t_ref):
                                suffix = rem_ref[len(t_ref):]
                                expected_alt = prefix + t_alt + suffix
                                if alt == expected_alt:
                                    target_match = (f"ALT_{alt_idx}", cand)
                                    break

                    # Break candidate loop if a match was found
                    if target_match:
                        
                        # Break candidate loop
                        break

        # Handle loci with no matching called candidate
        if target_match is None:
            
            # Check if any candidate at this coordinate had a non-missing called genotype
            if (c, p) in sample_calls:
                
                # Inspect candidates at this coordinate for called off-target genotypes
                for cand in sample_calls[(c, p)]:
                    
                    # Extract raw genotype tokens
                    raw_tokens = cand["gt"].replace("|", "/").split("/")
                    
                    # Flag as off-target masked if sample carried a called allele not matching target
                    if cand["gt"] not in ("./.", ".|.", ".") and any(tok != "." for tok in raw_tokens):
                        
                        # Record off-target masking event for this locus
                        was_masked_offtarget = True
                        
                        # Break candidate inspection loop
                        break
            
            # Use missing fallback if no off-target call was masked, otherwise append missing call
            col_values.append(missing_call)

        # Handle matched candidate call
        else:
            
            # Unpack matched call type and candidate dictionary
            call_type, cand = target_match
            
            # Extract raw genotype string
            raw_gt = cand["gt"]
            
            # Extract sample subfield values list
            sample_val = cand["subfields"]

            # Determine genotype delimiter character (slash or pipe)
            sep = "/" if "/" in raw_gt else "|"
            
            # Split raw genotype into individual allele tokens
            gt_alleles = raw_gt.split(sep)

            # Handle homozygous reference output
            if call_type == "0/0":
                
                # Set output genotype to 0/0
                gt_out = f"0{sep}0"

            # Handle missing call output
            elif call_type == "./.":
                
                # Set output genotype to ./.
                gt_out = f".{sep}."

            # Handle alternate allele call output
            else:
                
                # Extract target alternate allele index string
                target_alt_idx = str(call_type.split("_")[1])
                
                # Initialize validity flag
                is_valid = True
                
                # Initialize list for projected allele tokens
                new_alleles = []

                # Iterate through raw genotype allele tokens
                for a in gt_alleles:
                    
                    # Map reference allele to 0
                    if a == "0":
                        
                        # Append reference allele token
                        new_alleles.append("0")
                    
                    # Map matched target alternate allele to 1
                    elif a == target_alt_idx:
                        
                        # Append alternate allele token
                        new_alleles.append("1")
                    
                    # Flag off-target alleles as invalid
                    else:
                        
                        # Set validity flag to false
                        is_valid = False
                        
                        # Break allele loop
                        break

                # Check if genotype was invalidated by an off-target alternate allele
                if not is_valid and any(a not in ("0", target_alt_idx, ".") for a in gt_alleles):
                    
                    # Record off-target masking event for this locus
                    was_masked_offtarget = True

                # Assign projected genotype string or mask to missing
                gt_out = sep.join(new_alleles) if is_valid else f".{sep}."

            # Handle GT-only output mode
            if not args.full_format:
                
                # Append genotype string to column values
                col_values.append(gt_out)

            # Handle full TVC FORMAT output mode
            else:
                
                # Check if projected call resulted in missing genotype
                if gt_out == f".{sep}.":
                    
                    # Append missing call representation
                    col_values.append(missing_call)
                
                # Emit full format fields aligned strictly to canonical 17-field TVC schema
                else:
                    
                    # Map raw FORMAT keys to raw sample subfield values
                    raw_fmt_map = dict(zip(cand["fmt"], sample_val))
                    
                    # Determine 0-based target ALT slice index for Number=A FORMAT subfields
                    alt_slice_idx = (
                        int(call_type.split("_")[1]) - 1
                        if call_type.startswith("ALT_")
                        else 0
                    )
                    
                    # Initialize list for strictly aligned output FORMAT subfield values
                    aligned_vals = []
                    
                    # Populate each canonical FORMAT subfield in exact header order
                    for fkey in FULL_FORMAT_KEYS:
                        
                        # Use projected genotype for GT field
                        if fkey == "GT":
                            
                            # Append projected genotype token
                            aligned_vals.append(gt_out)
                        
                        # Slice Number=A fields to the single canonical target ALT allele
                        elif fkey in NUMBER_A_FORMAT_KEYS:
                            
                            # Fetch raw subfield value or missing dot
                            fval = raw_fmt_map.get(fkey, ".")
                            
                            # Slice comma-separated multiallelic values to target ALT index
                            if "," in fval:
                                
                                # Split comma-separated per-ALT values
                                fparts = fval.split(",")
                                
                                # Select target ALT value if index is in bounds
                                fval = fparts[alt_slice_idx] if alt_slice_idx < len(fparts) else "."
                            
                            # Append single-ALT value
                            aligned_vals.append(fval)
                        
                        # Emit scalar Number=1 fields directly
                        else:
                            
                            # Append scalar subfield value or missing dot
                            aligned_vals.append(raw_fmt_map.get(fkey, "."))
                    
                    # Append colon-joined subfield string to column values
                    col_values.append(":".join(aligned_vals))

        # Record marker ID if this sample was masked to missing due to off-target alleles
        if was_masked_offtarget:
            
            # Append masked marker ID to off-target tracking list
            masked_offtarget_ids.append(mid)

    # Open output column file for writing
    with open(args.output, "w") as out_f:
        
        # Write designated line name as the first header row
        out_f.write(args.line_name + "\n")
        
        # Iterate through all projected target values
        for val in col_values:
            
            # Write target value row
            out_f.write(val + "\n")

    # Write per-sample off-target masked marker IDs sidecar if requested
    if getattr(args, "masked_output", None):
        
        # Open off-target masked IDs sidecar file for writing
        with open(args.masked_output, "w") as mf:
            
            # Iterate through masked marker IDs for this sample
            for masked_mid in masked_offtarget_ids:
                
                # Write masked marker ID line
                mf.write(masked_mid + "\n")


# ==============================================================================
# Subcommand 4: assemble-matrix
# ==============================================================================
def cmd_assemble_matrix(args):
    
    # Define maximum simultaneous open sample file handles to stay safely under OS ulimit -n (e.g. 1024)
    chunk_size = 250

    # Define FORMAT column descriptor string based on format mode
    fmt_string = ":".join(FULL_FORMAT_KEYS) if args.full_format else "GT"

    # Define fallback missing call string matching active format mode
    missing_fallback = "./." + ":." * (len(FULL_FORMAT_KEYS) - 1) if args.full_format else "./."

    # Load optional two-column contig rename map for output #CHROM column
    contig_map = load_contig_map(args.contig_map) if getattr(args, "contig_map", None) else {}

    # Initialize list of paths to horizontal sample block files (either raw col files or merged chunks)
    block_paths = []

    # Initialize list of temporary chunk files created during chunked assembly for cleanup
    temp_chunks = []

    # Initialize list of all sample column header names
    sample_names = []

    # Check if total sample count fits within a single open-file batch
    if args.total_samples <= chunk_size:
        
        # Use individual sample column files directly
        for i in range(1, args.total_samples + 1):
            
            # Append individual column file path
            block_paths.append(os.path.join(args.cols_dir, f"col_{i}.tsv"))

    # Otherwise pre-join sample columns in bounded chunks to avoid OS open-file limits
    else:
        
        # Initialize chunk index counter
        chunk_idx = 0

        # Iterate over sample indices in bounded increments of chunk_size
        for start_i in range(1, args.total_samples + 1, chunk_size):
            
            # Increment chunk counter
            chunk_idx += 1

            # Determine inclusive end index for current chunk
            end_i = min(start_i + chunk_size - 1, args.total_samples)

            # Define temporary horizontal chunk file path
            chunk_path = os.path.join(args.cols_dir, f"chunk_{chunk_idx}.tsv")

            # Open only the sample column files belonging to the current chunk
            chunk_handles = [
                open(os.path.join(args.cols_dir, f"col_{i}.tsv"), "r")
                for i in range(start_i, end_i + 1)
            ]

            # Write tab-joined horizontal rows for the current sample chunk
            with open(chunk_path, "w") as ch_out:
                
                # Read and join header row of sample names for this chunk
                chunk_headers = [fh.readline().rstrip("\r\n") for fh in chunk_handles]

                # Write tab-delimited sample names header row
                ch_out.write("\t".join(chunk_headers) + "\n")

                # Stream target rows in lockstep across the current chunk
                while True:
                    
                    # Read next line from first handle to check EOF
                    first_line = chunk_handles[0].readline()

                    # Stop streaming when end of column file is reached
                    if not first_line:
                        
                        # Exit row streaming loop
                        break

                    # Collect formatted call values across all handles in this chunk
                    vals = [first_line.rstrip("\r\n") or missing_fallback]

                    # Append remaining handle values for current row
                    for fh in chunk_handles[1:]:
                        
                        # Read and strip value from handle
                        v = fh.readline().rstrip("\r\n")

                        # Append value or format-matched missing call
                        vals.append(v if v else missing_fallback)

                    # Write tab-joined chunk row
                    ch_out.write("\t".join(vals) + "\n")

            # Close all handles for the completed chunk immediately
            for fh in chunk_handles:
                
                # Close handle
                fh.close()

            # Register chunk file for final horizontal assembly
            block_paths.append(chunk_path)

            # Register chunk file for post-assembly cleanup
            temp_chunks.append(chunk_path)

    # Open bounded set of block file handles for final horizontal VCF assembly
    block_handles = [open(bp, "r") for bp in block_paths]

    # Collect ordered sample header names from block headers
    for bh in block_handles:
        
        # Read sample name(s) header line from block file
        hdr_chunk = bh.readline().rstrip("\r\n")

        # Extend master sample names list
        sample_names.extend(hdr_chunk.split("\t"))

    # Open canonical targets file and output matrix file
    with open(args.targets, "r") as tf, open(args.output, "w") as out_f:
        
        # Construct standard VCF 4.2 data header column list
        header_cols = ["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT"] + sample_names
        
        # Write tab-delimited #CHROM header line
        out_f.write("\t".join(header_cols) + "\n")

        # Iterate through canonical target definitions
        for tline in tf:
            
            # Parse tab-delimited target locus fields
            c, p, m, r, a = tline.rstrip("\r\n").split("\t")
            
            # Apply optional contig rename map while keeping unlisted contigs unchanged
            out_c = contig_map.get(c, c)
            
            # Initialize VCF row with fixed standard metadata columns
            row = [out_c, p, m, r, a, ".", "PASS", ".", fmt_string]
            
            # Read projected call block from each open block file handle
            for bh in block_handles:
                
                # Read next call block line
                val = bh.readline().rstrip("\r\n")
                
                # Append call block or format-matched missing fallback
                row.append(val if val else missing_fallback)
            
            # Write complete horizontal VCF row
            out_f.write("\t".join(row) + "\n")

    # Close all block file handles
    for bh in block_handles:
        
        # Close block file handle
        bh.close()

    # Remove temporary chunk files if chunked assembly was used
    for cp in temp_chunks:
        
        # Delete temporary chunk file safely
        if os.path.exists(cp):
            
            # Unlink temporary chunk file
            os.remove(cp)


# ==============================================================================
# Subcommand 5: sort-vcf
# ==============================================================================
def cmd_sort_vcf(args):
    
    # Load custom contig ordering from file if provided by user
    custom_contigs = load_contig_order(args.contigs_file) if getattr(args, "contigs_file", None) else []

    # Load optional two-column contig rename map if provided by user
    contig_map = load_contig_map(args.contig_map) if getattr(args, "contig_map", None) else {}

    # Open input VCF and output sorted VCF files
    with open(args.input, "r") as f_in, open(args.output, "w") as f_out:
        
        # Initialize list to hold data rows for sorting
        data_lines = []

        # Initialize set to collect contig names appearing in input VCF
        seen_contigs = set()

        # Iterate through all lines in the input VCF
        for line in f_in:
            
            # Write header lines directly to the output VCF
            if line.startswith("#"):
                
                # Write header line
                f_out.write(line)
            
            # Collect data lines for coordinate sorting
            else:
                
                # Split data line into tab-delimited fields
                parts = line.rstrip("\n").split("\t")
                
                # Append row parts list to data lines
                data_lines.append(parts)
                
                # Record contig name in seen contigs set
                seen_contigs.add(parts[0])

        # Build contig ranking dictionary based on custom file or seen contigs
        contig_rank, _ = build_contig_rank(custom_contigs, seen_contigs)

        # Sort data rows by contig rank, natural sorting, and coordinate position
        data_lines.sort(key=lambda p: sort_key_record(p[0], int(p[1]), contig_rank))

        # Write sorted data rows to the output VCF
        for parts in data_lines:
            
            # Write tab-delimited data row
            f_out.write("\t".join(parts) + "\n")


# ==============================================================================
# Subcommand 6: generate-qc
# ==============================================================================
def cmd_generate_qc(args):
    
    # Initialize dictionary mapping marker IDs to off-target masked sample counts
    masked_offtarget_counts = {}

    # Load per-sample off-target masked marker IDs if masked directory was provided
    if getattr(args, "masked_dir", None) and os.path.isdir(args.masked_dir):
        
        # Iterate through all per-sample off-target masked sidecar files
        for mpath in sorted(glob.glob(os.path.join(args.masked_dir, "masked_*.tsv"))):
            
            # Open sidecar file for reading
            with open(mpath, "r") as mf:
                
                # Iterate through each masked marker ID line
                for mline in mf:
                    
                    # Strip whitespace and line endings
                    masked_mid = mline.strip()
                    
                    # Increment per-marker off-target masked counter if non-empty
                    if masked_mid:
                        
                        # Tally masked count for this marker ID
                        masked_offtarget_counts[masked_mid] = masked_offtarget_counts.get(masked_mid, 0) + 1

    # Initialize total homozygous reference call counter
    tot_hom_ref = 0

    # Initialize total heterozygous call counter
    tot_het = 0

    # Initialize total homozygous alternate call counter
    tot_hom_alt = 0

    # Initialize total raw uncalled missing counter
    tot_raw_missing = 0

    # Initialize total off-target masked missing counter
    tot_masked_offtarget = 0

    # Initialize total missing call counter
    tot_missing = 0

    # Initialize total evaluated target sites counter
    tot_sites = 0

    # Initialize sample count variable
    n_samples = 0

    # Open sorted VCF and companion QC TSV files
    with open(args.vcf, "r") as vf, open(args.qc_output, "w") as qf:
        
        # Write companion QC TSV header line
        qf.write(
            "#CHROM\tPOS\tID\tREF\tALT\tTOTAL_SAMPLES\tHOM_REF_COUNT\tHET_COUNT\tHOM_ALT_COUNT\t"
            "RAW_MISSING_COUNT\tMASKED_OFFTARGET_COUNT\tMISSING_COUNT\tCALL_RATE\n"
        )

        # Iterate through all lines in the sorted VCF
        for line in vf:
            
            # Skip header lines
            if line.startswith("#"):
                
                # Continue to next line
                continue
            
            # Parse tab-delimited row columns
            parts = line.rstrip("\n").split("\t")
            
            # Extract locus coordinate and allele fields
            chrom, pos, mid, ref, alt = parts[0], parts[1], parts[2], parts[3], parts[4]
            
            # Extract sample call columns starting from column index 9
            samples = parts[9:]
            
            # Record number of multiplexed samples
            n_samples = len(samples)

            # Initialize per-marker homozygous reference counter
            hr = 0

            # Initialize per-marker heterozygous counter
            het = 0

            # Initialize per-marker homozygous alternate counter
            ha = 0

            # Initialize per-marker missing counter
            missing = 0

            # Iterate through each sample genotype call
            for s in samples:
                
                # Extract GT subfield
                gt = s.split(":")[0]

                # Tally homozygous reference calls
                if gt in ("0/0", "0|0"):
                    
                    # Increment homozygous reference counter
                    hr += 1

                # Tally heterozygous calls
                elif gt in ("0/1", "1/0", "0|1", "1|0"):
                    
                    # Increment heterozygous counter
                    het += 1

                # Tally homozygous alternate calls
                elif gt in ("1/1", "1|1"):
                    
                    # Increment homozygous alternate counter
                    ha += 1

                # Tally missing calls
                else:
                    
                    # Increment missing counter
                    missing += 1

            # Resolve per-marker off-target masked count bounded by total missing count
            masked_offtarget = min(masked_offtarget_counts.get(mid, 0), missing)

            # Compute raw uncalled missing count by subtracting off-target masked count
            raw_missing = missing - masked_offtarget

            # Accumulate global call counts
            tot_hom_ref += hr

            # Accumulate global heterozygous counts
            tot_het += het

            # Accumulate global homozygous alternate counts
            tot_hom_alt += ha

            # Accumulate global raw uncalled missing counts
            tot_raw_missing += raw_missing

            # Accumulate global off-target masked missing counts
            tot_masked_offtarget += masked_offtarget

            # Accumulate global missing counts
            tot_missing += missing

            # Increment total sites counter
            tot_sites += 1

            # Compute number of non-missing calls at this site
            called = hr + het + ha

            # Compute marker call rate string formatted to 4 decimals
            call_rate = f"{(called / n_samples):.4f}" if n_samples > 0 else "0.0000"

            # Write marker audit row to companion QC report
            qf.write(
                f"{chrom}\t{pos}\t{mid}\t{ref}\t{alt}\t{n_samples}\t{hr}\t{het}\t{ha}\t"
                f"{raw_missing}\t{masked_offtarget}\t{missing}\t{call_rate}\n"
            )

    # Compute overall total calls across all sites and samples
    total_calls = tot_hom_ref + tot_het + tot_hom_alt + tot_missing

    # Print blank line before console audit summary
    print("")

    # Print top border of console audit summary
    print("================================================================================")

    # Print pipeline completion banner title
    print(" AgriSeq Quick Pipeline Complete!")

    # Print divider line of console audit summary
    print("================================================================================")

    # Print final output VCF path
    print(f" Output VCF File : {args.final_vcf}")

    # Print CSI index note explaining Tabix omission
    print(f" CSI Index File  : {args.final_vcf}.csi (Tabix .tbi omitted due to >512 Mbp wheat chromosomes)")

    # Print companion QC TSV path
    print(f" Companion QC TSV: {args.qc_output}")

    # Print total evaluated sites count
    print(f" Total Sites     : {tot_sites}")

    # Print total multiplexed samples count
    print(f" Total Samples   : {n_samples}")

    # Print formatted genotype call counts including raw vs off-target masked missing breakdown
    print(
        f" Genotype Counts : Hom-Ref(0/0)={tot_hom_ref:,} | Het(0/1)={tot_het:,} | "
        f"Hom-Alt(1/1)={tot_hom_alt:,} | Missing(./.)={tot_missing:,} "
        f"(Raw={tot_raw_missing:,}, Masked-OffTarget={tot_masked_offtarget:,})"
    )

    # Check if total calls is greater than zero
    if total_calls > 0:
        
        # Calculate overall percentage call rate
        overall_call_rate = ((total_calls - tot_missing) / total_calls) * 100
        
        # Print overall percentage call rate
        print(f" Overall Call Rate: {overall_call_rate:.2f}%")

    # Print bottom border of console audit summary
    print("================================================================================")


# ==============================================================================
# CLI Dispatcher
# ==============================================================================
def main():
    
    # Initialize argument parser with pipeline description
    parser = argparse.ArgumentParser(description="AgriSeq Quick Multiplexer Helper")

    # Initialize subparser container for subcommands
    subparsers = parser.add_subparsers(dest="command", required=True)

    # Subcommand: index-samples
    p_idx = subparsers.add_parser("index-samples")
    
    # Add argument for index manifest output path
    p_idx.add_argument("--output", required=True)
    
    # Add argument for input zip directory
    p_idx.add_argument("--zip-dir", default=None)
    
    # Add argument for input pre-extracted directory
    p_idx.add_argument("--input-dir", default=None)
    
    # Add argument for sample mapping file
    p_idx.add_argument("--map-file", default=None)
    
    # Add argument for lines subset list file
    p_idx.add_argument("--lines-file", default=None)
    
    # Set default execution function for index-samples
    p_idx.set_defaults(func=cmd_index_samples)

    # Subcommand: prepare-manifest
    p_man = subparsers.add_parser("prepare-manifest")
    
    # Add argument for raw target manifest input path
    p_man.add_argument("--manifest", required=True)
    
    # Add argument for clean sorted targets output path
    p_man.add_argument("--output-targets", required=True)
    
    # Add argument for ordered contigs output path
    p_man.add_argument("--output-contigs", required=True)
    
    # Add argument for optional headless custom contigs sort order file
    p_man.add_argument("--contigs-file", default=None)

    # Add argument for optional two-column contig rename map file
    p_man.add_argument("--contig-map", default=None)
    
    # Set default execution function for prepare-manifest
    p_man.set_defaults(func=cmd_prepare_manifest)

    # Subcommand: project-sample
    p_proj = subparsers.add_parser("project-sample")
    
    # Add argument for source input type (ZIP or FILE)
    p_proj.add_argument("--source-type", required=True, choices=["ZIP", "FILE"])
    
    # Add argument for container file or archive path
    p_proj.add_argument("--container", required=True)
    
    # Add argument for inner entry path inside container zip
    p_proj.add_argument("--inner", default="")
    
    # Add argument for clean targets manifest path
    p_proj.add_argument("--targets", required=True)
    
    # Add argument for single-column output file path
    p_proj.add_argument("--output", required=True)
    
    # Add argument for designated sample line name
    p_proj.add_argument("--line-name", required=True)
    
    # Add argument for optional per-sample off-target masked marker IDs output file
    p_proj.add_argument("--masked-output", default=None)

    # Add flag to retain full TVC FORMAT fields
    p_proj.add_argument("--full-format", action="store_true")
    
    # Set default execution function for project-sample
    p_proj.set_defaults(func=cmd_project_sample)

    # Subcommand: assemble-matrix
    p_asm = subparsers.add_parser("assemble-matrix")
    
    # Add argument for clean targets manifest path
    p_asm.add_argument("--targets", required=True)
    
    # Add argument for directory containing sample column files
    p_asm.add_argument("--cols-dir", required=True)
    
    # Add argument for total sample count integer
    p_asm.add_argument("--total-samples", type=int, required=True)
    
    # Add argument for horizontal matrix output path
    p_asm.add_argument("--output", required=True)
    
    # Add flag to retain full TVC FORMAT fields
    p_asm.add_argument("--full-format", action="store_true")

    # Add argument for optional two-column contig rename map file
    p_asm.add_argument("--contig-map", default=None)
    
    # Set default execution function for assemble-matrix
    p_asm.set_defaults(func=cmd_assemble_matrix)

    # Subcommand: sort-vcf
    p_sort = subparsers.add_parser("sort-vcf")
    
    # Add argument for unsorted VCF input path
    p_sort.add_argument("--input", required=True)
    
    # Add argument for sorted VCF output path
    p_sort.add_argument("--output", required=True)
    
    # Add argument for optional headless custom contigs sort order file
    p_sort.add_argument("--contigs-file", default=None)
    
    # Set default execution function for sort-vcf
    p_sort.set_defaults(func=cmd_sort_vcf)

    # Subcommand: generate-qc
    p_qc = subparsers.add_parser("generate-qc")
    
    # Add argument for sorted VCF input path
    p_qc.add_argument("--vcf", required=True)
    
    # Add argument for companion QC TSV output path
    p_qc.add_argument("--qc-output", required=True)
    
    # Add argument for final compressed VCF path
    p_qc.add_argument("--final-vcf", required=True)

    # Add argument for optional directory containing per-sample off-target masked sidecar files
    p_qc.add_argument("--masked-dir", default=None)
    
    # Set default execution function for generate-qc
    p_qc.set_defaults(func=cmd_generate_qc)

    # Parse command line arguments from sys.argv
    args = parser.parse_args()

    # Dispatch to the configured subcommand handler function
    args.func(args)


# Check if script is executed as primary entry point
if __name__ == "__main__":
    
    # Invoke main CLI dispatcher
    main()
