# --- repo path bootstrap (auto-added; makes all paths portable) ---
import os as _os, sys as _sys
_sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
_sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))
from _runtime import RUNTIME, DATA_DIR, OUTPUTS_DIR, _rp
# -------------------------------------------------------------------

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from scipy import stats
import seaborn as sns
from adjustText import adjust_text
from matplotlib.lines import Line2D

# ============================================================
# 1. LOAD YOUR DATA
# ============================================================

csv_path = _rp(r"outputs\aa_frequencies_SMU\aa_frequencies_costs_SMU.csv")

# Load the data
df = pd.read_csv(csv_path)

# Rename columns
df = df.rename(columns={
    'Frequency_Percent': 'Frequency_Percent',
    'Relative_Cost': 'Relative_Cost',
    'Phosphate_Cost_Bsub': 'Phosphate_Cost_Bsub',
    'Relative_Benefit': 'Relative_Benefit'
})

# Fill NaN benefits with 0
df['Relative_Benefit'] = df['Relative_Benefit'].fillna(0)

# Convert Relative Benefit to percentage (multiply by 100)
df['Relative_Benefit_Percent'] = df['Relative_Benefit'] * 100

# ============================================================
# 2. FUNCTION TO CREATE INDIVIDUAL SCATTER PLOT
# ============================================================

def create_scatter_plot(df, title_suffix="", filename_suffix="", exclude_aa=[]):
    """Create scatter plot using seaborn with automatic label positioning"""
    
    # Filter out excluded amino acids
    if exclude_aa:
        plot_df = df[~df['Amino_Acid'].isin(exclude_aa)].copy()
        print(f"Excluding: {', '.join(exclude_aa)}")
        print(f"Plotting {len(plot_df)} amino acids")
    else:
        plot_df = df.copy()
    
    # Set seaborn style
    sns.set_theme(style="whitegrid", context="notebook", font_scale=1.2)
    
    # Create figure
    fig, ax = plt.subplots(figsize=(12, 9))
    
    # Calculate regression
    slope, intercept, r_value, p_value, std_err = stats.linregress(
        plot_df['Phosphate_Cost_Bsub'], 
        plot_df['Relative_Cost']
    )
    
    # Create scatter plot with seaborn
    sns.scatterplot(
        data=plot_df,
        x='Phosphate_Cost_Bsub',
        y='Relative_Cost',
        s=250,
        color='#2c3e50',
        alpha=0.7,
        edgecolor='white',
        linewidth=1.5,
        ax=ax,
        zorder=2
    )
    
    # Add regression line with seaborn
    sns.regplot(
        x='Phosphate_Cost_Bsub',
        y='Relative_Cost',
        data=plot_df,
        scatter=False,
        color='#e74c3c',
        line_kws={'linewidth': 2.5},
        ax=ax,
        label=None
    )
    
    # Add labels with automatic positioning
    texts = []
    for _, row in plot_df.iterrows():
        text = ax.text(
            row['Phosphate_Cost_Bsub'], 
            row['Relative_Cost'],
            row['Amino_Acid'],
            fontsize=12, 
            fontweight='bold',
            ha='center', 
            va='center',
            bbox=dict(
                boxstyle="round,pad=0.3",
                facecolor='white',
                edgecolor='gray',
                alpha=0.8,
                linewidth=0.5
            )
        )
        texts.append(text)
    
    # Auto-adjust labels
    adjust_text(
        texts,
        x=plot_df['Phosphate_Cost_Bsub'],
        y=plot_df['Relative_Cost'],
        arrowprops=dict(
            arrowstyle='-',
            color='gray',
            lw=0.5,
            alpha=0.6
        ),
        expand_points=(1.2, 1.5),
        expand_text=(1.2, 1.5),
        force_points=(0.1, 0.1),
        force_text=(0.1, 0.1),
        lim=500,
        precision=0.01
    )
    
    # Customize with seaborn
    ax.set_xlabel('Phosphate Cost (ATP equivalents)', fontsize=14, fontweight='bold')
    ax.set_ylabel('Relative Metabolic Cost (AU)', fontsize=14, fontweight='bold')
    ax.set_title(
        f'Phosphate Cost vs Metabolic Cost of Amino Acids{title_suffix}',
        fontsize=16,
        fontweight='bold',
        pad=20
    )
    
    # Create custom legend with side-by-side statistics
    legend_text = f'R² = {r_value**2:.3f}    p = {p_value:.3e}'
    
    # Add custom legend
    legend = ax.legend(
        handles=[Line2D([0], [0], color='#e74c3c', linewidth=2.5)],
        labels=[legend_text],
        loc='upper left',
        fontsize=12,
        framealpha=0.95,
        edgecolor='#2c3e50',
        facecolor='white',
        fancybox=False,
        handlelength=3,
        handletextpad=0.5,
        borderpad=0.8,
        labelspacing=0.5,
        borderaxespad=0.5
    )
    
    # Style the legend box
    legend.get_frame().set_linewidth(1.5)
    legend.get_frame().set_alpha(0.95)
    
    plt.tight_layout()
    
    # Save
    output_path = _rp(r"outputs\aa_frequencies_SMU\phosphate_vs_metabolic_cost{}.png").format(filename_suffix)
    plt.savefig(output_path, dpi=300, bbox_inches='tight', facecolor='white')
    plt.close()
    
    print(f"Figure saved: {output_path}")
    print(f"Statistics: R² = {r_value**2:.4f}, p = {p_value:.3e}, n = {len(plot_df)}")
    
    return r_value**2, p_value

# ============================================================
# 3. FUNCTION TO PLOT RELATIVE COST VS RELATIVE BENEFIT (%)
# ============================================================

def create_cost_vs_benefit_plot(df):
    """Create scatter plot of Relative Metabolic Cost vs Relative Benefit (%) with average lines"""
    
    # Set seaborn style
    sns.set_theme(style="whitegrid", context="notebook", font_scale=1.2)
    
    # Create figure
    fig, ax = plt.subplots(figsize=(12, 9))
    fig.patch.set_facecolor('white')
    
    # Scatter plot using percentage benefit
    sns.scatterplot(
        data=df,
        x='Relative_Cost',
        y='Relative_Benefit_Percent',
        s=250,
        color='#2c3e50',
        alpha=0.7,
        edgecolor='white',
        linewidth=1.5,
        ax=ax,
        zorder=2
    )
    
    # Calculate averages (in percentage)
    avg_cost = df['Relative_Cost'].mean()
    avg_benefit_percent = df['Relative_Benefit_Percent'].mean()
    
    # Add average lines
    ax.axvline(x=avg_cost, color='#e74c3c', linestyle='--', linewidth=1.5, alpha=0.7, label=f'Avg Cost = {avg_cost:.3f}')
    ax.axhline(y=avg_benefit_percent, color='#3498db', linestyle='--', linewidth=1.5, alpha=0.7, label=f'Avg Benefit = {avg_benefit_percent:.1f}%')
    
    # Annotations for specific amino acids (N, E, Q, D)
    highlight_aa = ['N', 'E', 'Q', 'D']
    
    # Add all labels using adjustText for automatic positioning
    texts = []
    for _, row in df.iterrows():
        aa = row['Amino_Acid']
        x = row['Relative_Cost']
        y = row['Relative_Benefit_Percent']
        
        if aa in highlight_aa:
            text = ax.text(
                x, y, aa,
                fontsize=12,
                fontweight='bold',
                color='#e74c3c',
                ha='center',
                va='center',
                bbox=dict(
                    boxstyle="round,pad=0.3",
                    facecolor='white',
                    edgecolor='#e74c3c',
                    alpha=0.9,
                    linewidth=1.5
                )
            )
        else:
            text = ax.text(
                x, y, aa,
                fontsize=12,
                fontweight='bold',
                ha='center',
                va='center',
                bbox=dict(
                    boxstyle="round,pad=0.3",
                    facecolor='white',
                    edgecolor='gray',
                    alpha=0.8,
                    linewidth=0.5
                )
            )
        texts.append(text)
    
    # Auto-adjust labels
    adjust_text(
        texts,
        x=df['Relative_Cost'],
        y=df['Relative_Benefit_Percent'],
        arrowprops=dict(
            arrowstyle='-',
            color='gray',
            lw=0.5,
            alpha=0.6
        ),
        expand_points=(1.2, 1.5),
        expand_text=(1.2, 1.5),
        force_points=(0.1, 0.1),
        force_text=(0.1, 0.1),
        lim=500,
        precision=0.01
    )
    
    # Customize axes
    ax.set_xlabel('Relative Metabolic Cost (AU)', fontsize=14, fontweight='bold')
    ax.set_ylabel('Relative Benefit (%)', fontsize=14, fontweight='bold')
    ax.set_title('Relative Metabolic Cost vs Relative Benefit of Amino Acids',
                fontsize=16, fontweight='bold', pad=20)
    
    # Add padding to limits
    x_padding = (df['Relative_Cost'].max() - df['Relative_Cost'].min()) * 0.08
    y_padding = (df['Relative_Benefit_Percent'].max() - df['Relative_Benefit_Percent'].min()) * 0.08
    ax.set_xlim(df['Relative_Cost'].min() - x_padding, df['Relative_Cost'].max() + x_padding)
    ax.set_ylim(df['Relative_Benefit_Percent'].min() - y_padding, df['Relative_Benefit_Percent'].max() + y_padding)
    
    # Grid
    ax.grid(True, alpha=0.15, linestyle='--', linewidth=0.8)
    
    # Spine styling
    for spine in ax.spines.values():
        spine.set_color('#cccccc')
        spine.set_linewidth(0.8)
    
    # Add legend for the average lines (no box)
    legend = ax.legend(loc='upper right', fontsize=11, frameon=False)
    
    plt.tight_layout()
    
    # Save
    output_path = _rp(r"outputs\aa_frequencies_SMU\cost_vs_benefit.png")
    plt.savefig(output_path, dpi=300, bbox_inches='tight', facecolor='white')
    plt.close()
    
    print(f"Figure saved: {output_path}")
    print(f"Average Cost: {avg_cost:.4f}")
    print(f"Average Benefit: {avg_benefit_percent:.2f}%")
    
    return df

# ============================================================
# 4. FUNCTION TO PLOT BENEFIT/COST RATIO BARPLOT (ASCENDING)
# ============================================================

def create_benefit_cost_ratio_barplot(df):
    """Create barplot of Benefit/Cost ratio in ascending order with average line"""
    
    # Calculate Benefit/Cost ratio (using percentage benefit)
    df_ratio = df.copy()
    df_ratio['Benefit_Cost_Ratio'] = df_ratio['Relative_Benefit_Percent'] / df_ratio['Relative_Cost']
    
    # Sort by ratio ascending
    df_sorted = df_ratio.sort_values('Benefit_Cost_Ratio', ascending=True).reset_index(drop=True)
    
    # Calculate average ratio
    avg_ratio = df_sorted['Benefit_Cost_Ratio'].mean()
    
    # Set seaborn style
    sns.set_theme(style="whitegrid", context="notebook", font_scale=1.2)
    
    # Create figure
    fig, ax = plt.subplots(figsize=(14, 8))
    fig.patch.set_facecolor('white')
    
    # Create color gradient based on ratio values
    colors = plt.cm.RdYlGn(df_sorted['Benefit_Cost_Ratio'] / df_sorted['Benefit_Cost_Ratio'].max())
    
    # Barplot
    bars = ax.bar(df_sorted['Amino_Acid'],
                  df_sorted['Benefit_Cost_Ratio'],
                  color=colors,
                  edgecolor='white',
                  linewidth=1.5,
                  alpha=0.8)
    
    # Add value labels on top of bars
    for bar in bars:
        height = bar.get_height()
        ax.text(bar.get_x() + bar.get_width()/2., height + 0.001,
                f'{height:.3f}',
                ha='center',
                va='bottom',
                fontsize=10,
                fontweight='bold')
    
    # Customize axes
    ax.set_xlabel('Amino Acid', fontsize=14, fontweight='bold')
    ax.set_ylabel('Benefit (% / Metabolic Cost)', fontsize=14, fontweight='bold')
    ax.set_title('Benefit-to-Cost Ratio of Amino Acids (Ascending Order)',
                fontsize=16, fontweight='bold', pad=20)
    
    # Keep x-axis labels horizontal
    plt.xticks(rotation=0, ha='center', fontsize=11)
    plt.yticks(fontsize=11)
    
    # Add horizontal line at average ratio
    ax.axhline(y=avg_ratio, color='#e74c3c', linestyle='--', linewidth=2.0, 
               alpha=0.7, label=f'Average = {avg_ratio:.3f}')
    
    # Grid
    ax.grid(True, alpha=0.15, linestyle='--', linewidth=0.8, axis='y')
    
    # Legend
    ax.legend(loc='upper left', fontsize=11, framealpha=0.95)
    
    # Spine styling
    for spine in ax.spines.values():
        spine.set_color('#cccccc')
        spine.set_linewidth(0.8)
    
    plt.tight_layout()
    
    # Save
    output_path = _rp(r"outputs\aa_frequencies_SMU\benefit_cost_ratio.png")
    plt.savefig(output_path, dpi=300, bbox_inches='tight', facecolor='white')
    plt.close()
    
    print(f"Figure saved: {output_path}")
    print(f"\nAverage Benefit/Cost ratio: {avg_ratio:.3f}")
    print(f"\nTop 5 amino acids by Benefit/Cost ratio:")
    top5 = df_sorted.nlargest(5, 'Benefit_Cost_Ratio')
    for idx, row in top5.iterrows():
        print(f"  {row['Amino_Acid']}: {row['Benefit_Cost_Ratio']:.3f}")
    
    print(f"\nBottom 5 amino acids by Benefit/Cost ratio:")
    bottom5 = df_sorted.nsmallest(5, 'Benefit_Cost_Ratio')
    for idx, row in bottom5.iterrows():
        print(f"  {row['Amino_Acid']}: {row['Benefit_Cost_Ratio']:.3f}")
    
    return df_sorted

# ============================================================
# 5. FUNCTION TO PLOT SECRETORY MACHINERY COST BARPLOT
# ============================================================

def create_secretory_cost_barplot(df):
    """Create vertical barplot of metabolic cost contribution to secretory machinery"""
    
    # Calculate frequency-weighted cost contribution
    df_copy = df.copy()
    df_copy['Cost_Contribution'] = df_copy['Frequency_Percent'] * df_copy['Relative_Cost'] / df_copy['Frequency_Percent'].sum()
    
    # Sort by cost contribution descending
    df_sorted = df_copy.sort_values('Cost_Contribution', ascending=False).reset_index(drop=True)
    
    # Calculate weighted average for reference line
    weighted_relative_cost = np.average(df_copy['Relative_Cost'], weights=df_copy['Frequency_Percent'])
    
    # Set seaborn style
    sns.set_theme(style="whitegrid", context="notebook", font_scale=1.2)
    
    # Create figure
    fig, ax = plt.subplots(figsize=(14, 8))
    fig.patch.set_facecolor('white')
    
    # Create color gradient based on contribution
    colors = plt.cm.Blues(df_sorted['Cost_Contribution'] / df_sorted['Cost_Contribution'].max() * 0.8 + 0.2)
    
    # Vertical barplot
    bars = ax.bar(df_sorted['Amino_Acid'],
                  df_sorted['Cost_Contribution'],
                  color=colors,
                  edgecolor='white',
                  linewidth=1.5,
                  alpha=0.85)
    
    # Add value labels on top of bars
    for bar in bars:
        height = bar.get_height()
        ax.text(bar.get_x() + bar.get_width()/2., height + 0.002,
                f'{height:.3f}',
                ha='center',
                va='bottom',
                fontsize=10,
                fontweight='bold')
    
    # Customize axes
    ax.set_xlabel('Amino Acid', fontsize=14, fontweight='bold')
    ax.set_ylabel('Contribution to Total Machinery Metabolic Cost', fontsize=14, fontweight='bold')
    ax.set_title('Metabolic Cost Contribution to Secretory Machinery\n(Frequency × Relative Cost)',
                fontsize=16, fontweight='bold', pad=20)
    
    # Keep x-axis labels horizontal
    plt.xticks(rotation=0, ha='center', fontsize=11)
    plt.yticks(fontsize=11)
    
    # Add horizontal line at average contribution per amino acid
    avg_contribution = df_sorted['Cost_Contribution'].mean()
    ax.axhline(y=avg_contribution, color='#e74c3c', linestyle='--', linewidth=2.0, 
               alpha=0.7, label=f'Average = {avg_contribution:.3f}')
    
    # Grid
    ax.grid(True, alpha=0.15, linestyle='--', linewidth=0.8, axis='y')
    
    # Legend
    ax.legend(loc='upper right', fontsize=11, framealpha=0.95)
    
    # Spine styling
    for spine in ax.spines.values():
        spine.set_color('#cccccc')
        spine.set_linewidth(0.8)
    
    plt.tight_layout()
    
    # Save
    output_path = _rp(r"outputs\aa_frequencies_SMU\secretory_machinery_cost.png")
    plt.savefig(output_path, dpi=300, bbox_inches='tight', facecolor='white')
    plt.close()
    
    print(f"Figure saved: {output_path}")
    print(f"\nWeighted average relative cost: {weighted_relative_cost:.3f}")
    print(f"Total machinery cost contribution accounted: {df_sorted['Cost_Contribution'].sum():.3f}")
    print(f"\nTop 5 contributors to machinery cost:")
    top5 = df_sorted.head(5)
    for idx, row in top5.iterrows():
        print(f"  {row['Amino_Acid']}: {row['Cost_Contribution']:.3f} ({row['Frequency_Percent']:.1f}% freq, {row['Relative_Cost']:.3f}x cost)")
    
    print(f"\nBottom 5 contributors to machinery cost:")
    bottom5 = df_sorted.tail(5)
    for idx, row in bottom5.iterrows():
        print(f"  {row['Amino_Acid']}: {row['Cost_Contribution']:.3f} ({row['Frequency_Percent']:.1f}% freq, {row['Relative_Cost']:.3f}x cost)")
    
    return df_sorted

# ============================================================
# 6. CREATE ALL PLOTS
# ============================================================

print("=" * 50)
print("CREATING PLOT 1: ALL AMINO ACIDS (Phosphate vs Metabolic Cost)")
print("=" * 50)
r2_all, p_all = create_scatter_plot(df, title_suffix="", filename_suffix="")

print("\n" + "=" * 50)
print("CREATING PLOT 2: EXCLUDING M AND W (Phosphate vs Metabolic Cost)")
print("=" * 50)
r2_filtered, p_filtered = create_scatter_plot(df, 
                                              title_suffix=" (excluding M and W)", 
                                              filename_suffix="_no_MW",
                                              exclude_aa=['M', 'W'])

print("\n" + "=" * 50)
print("CREATING PLOT 3: COST VS BENEFIT SCATTER")
print("=" * 50)
df_cost_benefit = create_cost_vs_benefit_plot(df)

print("\n" + "=" * 50)
print("CREATING PLOT 4: BENEFIT/COST RATIO BARPLOT")
print("=" * 50)
df_ratio = create_benefit_cost_ratio_barplot(df)

print("\n" + "=" * 50)
print("CREATING PLOT 5: SECRETORY MACHINERY COST BARPLOT")
print("=" * 50)
df_secretory = create_secretory_cost_barplot(df)

print("\n" + "=" * 50)
print("SUMMARY")
print("=" * 50)
print(f"All amino acids (Phosphate vs Cost):     R² = {r2_all:.4f}, p = {p_all:.3e}")
print(f"Without M and W (Phosphate vs Cost):     R² = {r2_filtered:.4f}, p = {p_filtered:.3e}")
print(f"Improvement in R²:   {((r2_filtered - r2_all) / r2_all * 100):.1f}%")
print("=" * 50)
print("ALL DONE!")
print("\nGenerated plots:")
print("  1. phosphate_vs_metabolic_cost.png")
print("  2. phosphate_vs_metabolic_cost_no_MW.png")
print("  3. cost_vs_benefit.png")
print("  4. benefit_cost_ratio.png")
print("  5. secretory_machinery_cost.png")
print("=" * 50)