import hashlib
import colorsys

# Taken from Sarah's plots in the Google doc.
ALANINE_BLUE = "#625ee7"  # f"#{98:02x}{94:02x}{231:02x}"
VALINE_ORANGE = "#f3ac0a"  # f"#{243:02x}{172:02x}{10:02x}"


def generate_aa_color_dict(sequences: list[str]) -> dict[str, str]:
    colors = {
        # "HRRARS": "#aec7e8",  # Light Blue
        "HRRARS": "#2F2278",  # Sarah's A
        # "RRRARS": "#ffbb78",  # Light Orange
        "RRRARS": "#60A5FA",  # Sarah's A like
        # "PRRARS": "#98df8a",  # Light Green
        "PRRARS": "#9EDAE5",  # Sarah's A like
        # "HRRVRS": "#ff9896",  # Light Red
        # "RRRVRS": "#c5b0d5",  # Light Purple
        "HRRVRS": "#F3AC0A",  # Sarah's valine
        "RRRVRS": "#EA580C",  # Like Sarah's valine
        "PRRVRS": "#C2410C",  # Like Sarah's valine
        "HRWVRS": f"#{153:02x}{172:02x}{10:02x}",  # Like Sarah's valine
        "RRQVRS": "#F7B6D3",  # Like Sarah's valine
        "RRQARS": "#F7B6D3",
        # "RRQARS": "#1E40AF",  # Sarah's A like
        # "RRWARS": "#f7b6d3",  # Light Pink
        "RRWARS": "#9BA2E6",  # Sarah's A like
        "LRRARS": "#c7c7c7",  # Light Gray
        "RRLARS": "#dbdb8d",  # Light Olive
        "YRRARS": "#BFDBFE",  # Light Cyan
        "RRRSRS": "#cedb9c",  # Light Yellow-Green
        "HRRTRS": "#F08080",
        "Other": "#d3d3d3",  # Light gray for "Other" category
        "Unknown": "#808080",  # Medium gray for unknown
        "Unassigned": "#a9a9a9",  # Dark gray for unassigned
    }

    for seq in sequences:
        if seq not in colors:
            colors[seq] = generate_deterministic_color(seq)

    return colors


def orig_generate_aa_color_dict(
    sequences: list[str], base_colors=None, special_colors=None
) -> dict[str, str]:
    """
    Generate a consistent color dictionary for amino acid sequences.

    Parameters:
    - sequences: List of amino acid sequences to include
    - base_colors: List of base colors to use for common sequences
    - special_colors: Dict of specific sequence -> color mappings

    Returns:
    - Dictionary mapping amino acid sequences to hex colors
    """

    # Default high-contrast colors for the most common sequences
    if base_colors is None:
        base_colors = [
            "#1f77b4",  # Blue
            "#ff7f0e",  # Orange
            "#2ca02c",  # Green
            "#d62728",  # Red
            "#9467bd",  # Purple
            "#8c564b",  # Brown
            "#e377c2",  # Pink
            "#7f7f7f",  # Gray
            "#bcbd22",  # Olive
            "#17becf",  # Cyan
            "#aec7e8",  # Light Blue
            "#ffbb78",  # Light Orange
            "#98df8a",  # Light Green
            "#ff9896",  # Light Red
            "#c5b0d5",  # Light Purple
            "#c49c94",  # Light Brown
            "#f7b6d3",  # Light Pink
            "#c7c7c7",  # Light Gray
            "#dbdb8d",  # Light Olive
            "#9edae5",  # Light Cyan
            "#ad494a",  # Dark Red
            "#8c6d31",  # Dark Brown
            "#843c39",  # Dark Red-Brown
            "#7b4173",  # Dark Purple
            "#5254a3",  # Dark Blue
            "#bd9e39",  # Dark Yellow
            "#637939",  # Dark Green
            "#b5cf6b",  # Yellow-Green
            "#cedb9c",  # Light Yellow-Green
            "#d6616b",  # Rose
        ]

    # Special colors for specific sequences
    if special_colors is None:
        special_colors = {
            "Other": "#d3d3d3",  # Light gray for "Other" category
            "Unknown": "#808080",  # Medium gray for unknown
            "Unassigned": "#a9a9a9",  # Dark gray for unassigned
        }

    all_deterministic = False

    for seq in sequences:
        print(seq)

    if all_deterministic:
        color_dict = {seq: generate_deterministic_color(seq) for seq in sequences}
    else:
        color_dict = special_colors.copy()

        if sequences:
            # Sort sequences for consistent assignment
            sorted_sequences = sorted(
                [seq for seq in sequences if seq not in special_colors]
            )

            # Assign base colors to most common sequences
            for i, seq in enumerate(sorted_sequences):
                if i < len(base_colors):
                    color_dict[seq] = base_colors[i]
                else:
                    # Generate deterministic colors for remaining sequences
                    color_dict[seq] = generate_deterministic_color(seq)

    return color_dict


def generate_deterministic_color(sequence: str) -> str:
    """
    Generate a deterministic color based on the amino acid sequence.
    Same sequence will always get the same color.
    """
    # Create hash of the sequence
    hash_obj = hashlib.md5(sequence.encode())
    hash_hex = hash_obj.hexdigest()

    # Use first 6 characters as RGB values
    r = int(hash_hex[0:2], 16) / 255.0
    g = int(hash_hex[2:4], 16) / 255.0
    b = int(hash_hex[4:6], 16) / 255.0

    # Convert to HSV to ensure good saturation and value
    h, s, v = colorsys.rgb_to_hsv(r, g, b)

    # Ensure minimum saturation and value for visibility
    s = max(s, 0.6)  # At least 60% saturation
    v = max(v, 0.7)  # At least 70% value (brightness)

    # Convert back to RGB
    r, g, b = colorsys.hsv_to_rgb(h, s, v)

    # Convert to hex
    return f"#{int(r * 255):02x}{int(g * 255):02x}{int(b * 255):02x}"


# Pre-defined color dictionary for common amino acid sequences
# This covers the 20 standard amino acids and some common combinations
AMINO_ACID_COLORS = {
    # Single amino acids
    "A": "#1f77b4",  # Alanine - Blue
    "R": "#ff7f0e",  # Arginine - Orange
    "N": "#2ca02c",  # Asparagine - Green
    "D": "#d62728",  # Aspartic acid - Red
    "C": "#9467bd",  # Cysteine - Purple
    "Q": "#8c564b",  # Glutamine - Brown
    "E": "#e377c2",  # Glutamic acid - Pink
    "G": "#7f7f7f",  # Glycine - Gray
    "H": "#bcbd22",  # Histidine - Olive
    "I": "#17becf",  # Isoleucine - Cyan
    "L": "#aec7e8",  # Leucine - Light Blue
    "K": "#ffbb78",  # Lysine - Light Orange
    "M": "#98df8a",  # Methionine - Light Green
    "F": "#ff9896",  # Phenylalanine - Light Red
    "P": "#c5b0d5",  # Proline - Light Purple
    "S": "#c49c94",  # Serine - Light Brown
    "T": "#f7b6d3",  # Threonine - Light Pink
    "W": "#c7c7c7",  # Tryptophan - Light Gray
    "Y": "#dbdb8d",  # Tyrosine - Light Olive
    "V": "#9edae5",  # Valine - Light Cyan
    # Special categories
    "Other": "#d3d3d3",
    "Unknown": "#808080",
    "Unassigned": "#a9a9a9",
}


def get_aa_color(sequence, color_dict=None):
    """
    Get color for an amino acid sequence.

    Parameters:
    - sequence: Amino acid sequence string
    - color_dict: Optional custom color dictionary

    Returns:
    - Hex color string
    """
    if color_dict is None:
        color_dict = AMINO_ACID_COLORS

    # Return color if found in dictionary
    if sequence in color_dict:
        return color_dict[sequence]

    # Generate deterministic color for unknown sequences
    return generate_deterministic_color(sequence)


# Example usage functions
def create_color_dict_from_data(df, aa_column="AA", min_frequency=None):
    """
    Create a color dictionary from actual data.

    Parameters:
    - df: Polars DataFrame with amino acid sequences
    - aa_column: Name of the column containing amino acid sequences
    - min_frequency: If provided, only assign colors to sequences above this frequency

    Returns:
    - Dictionary mapping sequences to colors
    """
    import polars as pl

    # Get unique sequences
    if min_frequency:
        aa_counts = df.group_by(aa_column).agg(pl.len().alias("count"))
        sequences = (
            aa_counts.filter(pl.col("count") >= min_frequency)
            .select(aa_column)
            .to_series()
            .to_list()
        )
    else:
        sequences = df.select(aa_column).unique().to_series().to_list()

    return generate_aa_color_dict(sequences)


# Example of how to use with the plotting function
def get_sequence_color(sequence, color_dict):
    """Helper function to get color for a sequence, with fallback"""
    return color_dict.get(sequence, generate_deterministic_color(sequence))
