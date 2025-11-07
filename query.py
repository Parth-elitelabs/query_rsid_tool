import sqlite3
import sys
from datetime import datetime

def query_rsid(db_path, rsid):
    """
    Query all information related to an rsID from the consolidated database.
    Optimized to use indexes and batch queries for faster performance.
    
    Args:
        db_path: Path to the SQLite database file
        rsid: rsID to search for (e.g., 'rs1234567')
    
    Returns:
        Dictionary containing all related information
    """
    conn = sqlite3.connect(db_path)
    conn.row_factory = sqlite3.Row
    
    # Enable performance optimizations
    conn.execute("PRAGMA cache_size = -64000")  # 64MB cache
    conn.execute("PRAGMA temp_store = MEMORY")
    conn.execute("PRAGMA journal_mode = WAL")
    
    cursor = conn.cursor()
    
    results = {}
    
    print("  Checking ClinVar...")
    
    # Query ClinVar variants (uses idx_clinvar_rsid)
    cursor.execute("""
        SELECT * FROM clinvar_variants 
        WHERE rsid = ?
    """, (rsid,))
    results['clinvar'] = [dict(row) for row in cursor.fetchall()]
    
    print("  Checking dbSNP...")
    
    # Query dbSNP variants (uses idx_dbsnp_rsid)
    cursor.execute("""
        SELECT * FROM dbsnp_variants 
        WHERE rs_id = ?
    """, (rsid,))
    results['dbsnp'] = [dict(row) for row in cursor.fetchall()]

    # Collect gene symbols and OMIM numbers from ClinVar results
    gene_symbols = set()
    mim_numbers = set()
    
    for cv in results['clinvar']:
        if cv.get('genesymbol'):
            gene_symbols.add(cv['genesymbol'])
        if cv.get('omim'):
            mim_numbers.add(cv['omim'])

    print(f"  Found {len(gene_symbols)} related gene(s)")
    
    # Query OMIM genes using collected gene symbols AND MIM numbers
    results['omim'] = []
    
    if gene_symbols or mim_numbers:
        # Build query conditions
        conditions = []
        params = []
        
        if gene_symbols:
            placeholders = ','.join('?' * len(gene_symbols))
            conditions.append(f"approved_gene_symbol IN ({placeholders})")
            params.extend(list(gene_symbols))
        
        if mim_numbers:
            placeholders = ','.join('?' * len(mim_numbers))
            conditions.append(f"mim_number IN ({placeholders})")
            params.extend(list(mim_numbers))
        
        where_clause = ' OR '.join(conditions)
        
        cursor.execute(f"""
            SELECT * FROM omim_genes
            WHERE {where_clause}
        """, params)
        results['omim'] = [dict(row) for row in cursor.fetchall()]
    
    print("  Checking PharmGKB...")
    
    # PharmGKB queries (uses idx_pharmgkb_variant)
    results['pharmgkb_annotations'] = []
    results['pharmgkb_alleles'] = []
    
    cursor.execute("""
        SELECT * FROM pharmgkb_annotations 
        WHERE variant_haplotypes = ?
    """, (rsid,))
    results['pharmgkb_annotations'] = [dict(row) for row in cursor.fetchall()]
    
    # Get related alleles with joined annotation data (uses idx_pharmgkb_allele_id)
    annotation_ids = [ann['summary_annotation_id'] for ann in results['pharmgkb_annotations']]
    if annotation_ids:
        placeholders = ','.join('?' * len(annotation_ids))
        cursor.execute(f"""
            SELECT a.*, pa.gene, pa.drug_s, pa.phenotype_s, pa.level_of_evidence
            FROM pharmgkb_alleles a
            LEFT JOIN pharmgkb_annotations pa ON a.summary_annotation_id = pa.summary_annotation_id
            WHERE a.summary_annotation_id IN ({placeholders})
        """, annotation_ids)
        results['pharmgkb_alleles'] = [dict(row) for row in cursor.fetchall()]
    
    print("  Checking CPIC...")
    
    # Query CPIC data for related genes (batch queries)
    results['cpic_alleles'] = []
    results['cpic_pairs'] = []
    results['cpic_recommendations'] = []
    
    if gene_symbols:
        placeholders = ','.join('?' * len(gene_symbols))
        gene_list = list(gene_symbols)
        
        # Batch query for alleles (uses idx_cpic_allele_gene)
        cursor.execute(f"""
            SELECT * FROM cpic_allele 
            WHERE genesymbol IN ({placeholders})
        """, gene_list)
        results['cpic_alleles'] = [dict(row) for row in cursor.fetchall()]
        
        # Batch query for pairs (uses idx_cpic_pair_gene)
        cursor.execute(f"""
            SELECT * FROM cpic_pair_view 
            WHERE genesymbol IN ({placeholders})
        """, gene_list)
        results['cpic_pairs'] = [dict(row) for row in cursor.fetchall()]
        
        # Get all unique lookupkeys and batch query recommendations
        lookup_keys = list(set([pair['lookupkey'] for pair in results['cpic_pairs'] if pair.get('lookupkey')]))
        
        if lookup_keys:
            placeholders_lk = ','.join('?' * len(lookup_keys))
            cursor.execute(f"""
                SELECT * FROM cpic_recommendation_view 
                WHERE lookupkey IN ({placeholders_lk})
            """, lookup_keys)
            results['cpic_recommendations'] = [dict(row) for row in cursor.fetchall()]
    
    conn.close()
    return results

def format_output(rsid, results):
    """
    Format the query results into a structured text document.
    """
    lines = []
    lines.append("=" * 80)
    lines.append(f"GENETIC VARIANT REPORT FOR: {rsid}")
    lines.append(f"Generated: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}")
    lines.append("=" * 80)
    lines.append("")
    
    # Summary section
    lines.append("-" * 80)
    lines.append("SUMMARY")
    lines.append("-" * 80)
    lines.append(f"ClinVar variants found: {len(results['clinvar'])}")
    lines.append(f"dbSNP variants found: {len(results['dbsnp'])}")
    lines.append(f"OMIM genes found: {len(results['omim'])}")
    lines.append(f"PharmGKB annotations found: {len(results['pharmgkb_annotations'])}")
    lines.append(f"PharmGKB alleles found: {len(results['pharmgkb_alleles'])}")
    lines.append(f"CPIC gene-drug pairs found: {len(results['cpic_pairs'])}")
    lines.append(f"CPIC recommendations found: {len(results['cpic_recommendations'])}")
    lines.append("")
    
    # ClinVar Section
    lines.append("-" * 80)
    lines.append("CLINVAR VARIANTS")
    lines.append("-" * 80)
    if results['clinvar']:
        for i, variant in enumerate(results['clinvar'], 1):
            lines.append(f"\nVariant {i}:")
            lines.append(f"  Variation ID: {variant.get('alleleid', 'N/A')}")
            lines.append(f"  Gene: {variant.get('genesymbol', 'N/A')}")
            lines.append(f"  Location: chr{variant.get('chromosome', 'N/A')}:{variant.get('start', 'N/A')}-{variant.get('stop', 'N/A')}")
            lines.append(f"  Reference Allele: {variant.get('referenceallelevcf', 'N/A')}")
            lines.append(f"  Alternate Allele: {variant.get('alternateallelevcf', 'N/A')}")
            lines.append(f"  Clinical Significance: {variant.get('clinicalsignificance', 'N/A')}")
            lines.append(f"  Phenotypes: {variant.get('phenotypelist', 'N/A')}")
            if variant.get('omim'):
                lines.append(f"  OMIM: {variant.get('omim')}")
    else:
        lines.append("No ClinVar data found.")
    lines.append("")
    
    # dbSNP Section
    lines.append("-" * 80)
    lines.append("DBSNP VARIANTS")
    lines.append("-" * 80)
    if results['dbsnp']:
        for i, variant in enumerate(results['dbsnp'], 1):
            lines.append(f"\nVariant {i}:")
            lines.append(f"  rsID: {variant.get('rs_id', 'N/A')}")
            lines.append(f"  Chromosome: {variant.get('chromosome', 'N/A')}")
            lines.append(f"  Position: {variant.get('position', 'N/A')}")
            lines.append(f"  Reference: {variant.get('ref_allele', 'N/A')}")
            lines.append(f"  Alternate: {variant.get('alt_allele', 'N/A')}")
            if variant.get('GENEINFO'):
                lines.append(f"  Gene Info: {variant.get('GENEINFO')}")
            if variant.get('VC'):
                lines.append(f"  Variant Class: {variant.get('VC')}")
    else:
        lines.append("No dbSNP data found.")
    lines.append("")
    
    # OMIM Section
    lines.append("-" * 80)
    lines.append("OMIM GENES")
    lines.append("-" * 80)
    if results['omim']:
        for i, gene in enumerate(results['omim'], 1):
            lines.append(f"\nGene {i}:")
            lines.append(f"  Gene Symbol: {gene.get('approved_gene_symbol', 'N/A')}")
            lines.append(f"  Gene Name: {gene.get('gene_name', 'N/A')}")
            lines.append(f"  MIM Number: {gene.get('mim_number', 'N/A')}")
            lines.append(f"  Chromosome: {gene.get('chromosome', 'N/A')}")
            lines.append(f"  Location: {gene.get('cyto_location', 'N/A')}")
            if gene.get('phenotypes'):
                lines.append(f"  Phenotypes: {gene.get('phenotypes')}")
    else:
        lines.append("No OMIM gene data found.")
    lines.append("")
    
    # PharmGKB Section
    lines.append("-" * 80)
    lines.append("PHARMGKB ANNOTATIONS")
    lines.append("-" * 80)
    if results['pharmgkb_annotations']:
        for i, ann in enumerate(results['pharmgkb_annotations'], 1):
            lines.append(f"\nAnnotation {i}:")
            lines.append(f"  Annotation ID: {ann.get('summary_annotation_id', 'N/A')}")
            lines.append(f"  Gene: {ann.get('gene', 'N/A')}")
            lines.append(f"  Drug(s): {ann.get('drug_s', 'N/A')}")
            lines.append(f"  Phenotype(s): {ann.get('phenotype_s', 'N/A')}")
            lines.append(f"  Level of Evidence: {ann.get('level_of_evidence', 'N/A')}")
            if ann.get('url'):
                lines.append(f"  URL: {ann.get('url')}")
            
            # Show related alleles for this annotation
            related_alleles = [a for a in results['pharmgkb_alleles'] 
                             if a.get('summary_annotation_id') == ann.get('summary_annotation_id')]
            if related_alleles:
                lines.append(f"\n  Related Alleles ({len(related_alleles)}):")
                for j, allele in enumerate(related_alleles, 1):
                    lines.append(f"    Allele {j}:")
                    if allele.get('genotype_allele'):
                        lines.append(f"{allele.get('genotype_allele')}: {allele.get('annotation_text')}")
    else:
        lines.append("No PharmGKB annotations found.")
    lines.append("")
    
    # CPIC Section
    lines.append("-" * 80)
    lines.append("CPIC PHARMACOGENOMIC INFORMATION")
    lines.append("-" * 80)
    if results['cpic_pairs']:
        lines.append("\nGene-Drug Pairs:")
        for i, pair in enumerate(results['cpic_pairs'], 1):
            lines.append(f"\n  Pair {i}:")
            lines.append(f"    Gene: {pair.get('genesymbol', 'N/A')}")
            lines.append(f"    Drug: {pair.get('drugname', 'N/A')}")
            lines.append(f"    CPIC Level: {pair.get('cpiclevel', 'N/A')}")
            if pair.get('guidelinename'):
                lines.append(f"    Guideline: {pair.get('guidelinename')}")
            if pair.get('guidelineurl'):
                lines.append(f"    URL: {pair.get('guidelineurl')}")
    
    if results['cpic_recommendations']:
        lines.append("\nClinical Recommendations:")
        for i, rec in enumerate(results['cpic_recommendations'], 1):
            lines.append(f"\n  Recommendation {i}:")
            lines.append(f"    Drug: {rec.get('drugname', 'N/A')}")
            if rec.get('phenotypes'):
                lines.append(f"    Phenotypes: {rec.get('phenotypes')}")
            if rec.get('implications'):
                lines.append(f"    Implications: {rec.get('implications')}")
            if rec.get('drugrecommendation'):
                lines.append(f"    Recommendation: {rec.get('drugrecommendation')}")
            if rec.get('classification'):
                lines.append(f"    Classification: {rec.get('classification')}")
    
    if not results['cpic_pairs'] and not results['cpic_recommendations']:
        lines.append("No CPIC pharmacogenomic data found.")
    lines.append("")
    
    lines.append("=" * 80)
    lines.append("END OF REPORT")
    lines.append("=" * 80)
    
    return "\n".join(lines)

def main():
    if len(sys.argv) != 3:
        print("Usage: python query_rsid_optimized.py <database_path> <rsid>")
        print("Example: python query.py genomic_consolidated_clean.db rs1234567")
        sys.exit(1)
    
    db_path = sys.argv[1]
    rsid = sys.argv[2]
    
    # Ensure rsID has 'rs' prefix
    if not rsid.startswith('rs'):
        rsid = 'rs' + rsid
    
    print(f"Querying database for {rsid}...")
    start_time = datetime.now()
    
    try:
        results = query_rsid(db_path, rsid)
        output = format_output(rsid, results)
        
        # Write to file
        output_filename = f"{rsid}_report.txt"
        with open(output_filename, 'w') as f:
            f.write(output)
        
        end_time = datetime.now()
        elapsed = (end_time - start_time).total_seconds()
        
        print(f"\n✓ Report generated: {output_filename}")
        print(f"✓ Query completed in {elapsed:.2f} seconds")
        print("\nPreview:")
        print(output[:500] + "..." if len(output) > 500 else output)
        
    except sqlite3.Error as e:
        print(f"✗ Database error: {e}")
        sys.exit(1)
    except Exception as e:
        print(f"✗ Error: {e}")
        import traceback
        traceback.print_exc()
        sys.exit(1)

if __name__ == "__main__":
    main()