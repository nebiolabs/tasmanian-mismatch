// Unit tests for tasmanian-mismatch

use tasmanian_mismatch::*;

#[cfg(test)]
mod tests {
    use super::*;
    use rust_htslib::bam::header::HeaderRecord;
    use rust_htslib::bam::{Format, Header, HeaderView, Record, Writer};
    use std::collections::HashMap;
    use std::io::Cursor;

    #[test]
    fn test_complement() {
        assert_eq!(complement('A'), 'T');
        assert_eq!(complement('T'), 'A');
        assert_eq!(complement('C'), 'G');
        assert_eq!(complement('G'), 'C');
        assert_eq!(complement('N'), 'N');
    }

    #[test]
    fn test_base_to_char() {
        assert_eq!(base_to_char(b'A'), Some('A'));
        assert_eq!(base_to_char(b'C'), Some('C'));
        assert_eq!(base_to_char(b'G'), Some('G'));
        assert_eq!(base_to_char(b'T'), Some('T'));
        assert_eq!(base_to_char(b'N'), None);
        assert_eq!(base_to_char(b'X'), None);
    }

    #[test]
    fn test_correct_read_len_with_mode() {
        // No mode correction
        assert_eq!(correct_read_len_with_mode(10, 100, 0, false, 1), 10);

        // With mode correction for second half of read
        assert_eq!(correct_read_len_with_mode(60, 100, 150, false, 1), 110);

        // No correction for first half even with mode
        assert_eq!(correct_read_len_with_mode(40, 100, 150, false, 1), 40);

        // Insert mode, read 2: (2*100+10) - (90-30) = 150
        assert_eq!(correct_read_len_with_mode(30, 90, 100, true, 2), 150);

        // Reads longer than the mode keep their raw position instead of underflowing.
        assert_eq!(correct_read_len_with_mode(900, 1000, 150, false, 1), 900);
        assert_eq!(correct_read_len_with_mode(100, 1000, 150, true, 2), 100);
    }

    #[test]
    fn test_calculate_end_pos() {
        let header = Header::new();
        let header_view = HeaderView::from_header(&header);

        let sam_line: &[u8] = b"read1\t0\t*\t101\t60\t10M2D5M3I4N\t*\t0\t0\tACGTACGTACGTACGTAC\t*";
        let record = Record::from_sam(&header_view, sam_line).unwrap();
        let start_pos = record.pos();
        let cigar_view = record.cigar();

        let end_pos = calculate_end_pos(start_pos, &cigar_view);

        // Expected end pos = 100 (0-based) + 10 + 2 + 5 + 4 = 121
        assert_eq!(end_pos, 121);
    }

    #[test]
    fn test_compute_read_len_max_from_sample_bam() {
        // Create a temporary BAM file with known read lengths
        let bam_path = "test_sample.bam";
        let header = Header::new();
        let header_view = HeaderView::from_header(&header);

        {
            let mut bam_writer = Writer::from_path(bam_path, &header, Format::Bam).unwrap();

            let sam_lines: Vec<&[u8]> = vec![
                b"read1\t0\t*\t1\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII",
                b"read2\t0\t*\t1\t60\t15M\t*\t0\t0\tACGTACGTACGTACG\tIIIIIIIIIIIIIII",
                b"read3\t0\t*\t1\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII",
                b"read4\t0\t*\t1\t60\t20M\t*\t0\t0\tACGTACGTACGTACGTACGT\tIIIIIIIIIIIIIIIIIIII",
                b"read5\t0\t*\t1\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII",
            ];

            for sam_line in sam_lines {
                let record = Record::from_sam(&header_view, sam_line).unwrap();
                bam_writer.write(&record).unwrap();
            }
        }

        // Compute mode read length from sample BAM
        let mode_len = compute_read_len_max_from_sample_bam(bam_path, 10);

        // Clean up temporary BAM file
        std::fs::remove_file(bam_path).unwrap();

        // The max read length should be 20
        assert_eq!(mode_len, 20);
    }

    #[test]
    fn test_adjust_methylation_base_no_methylation() {
        // Without methylation mode, bases should not change
        assert_eq!(adjust_methylation_base('T', 'C', 1, false), 'T');
    }

    #[test]
    fn test_adjust_methylation_base_methylation() {
        // Read 1: C in ref, T in read -> collapse to C
        assert_eq!(adjust_methylation_base('T', 'C', 1, true), 'C');

        // Read 2: G in ref, A in read -> collapse to G
        assert_eq!(adjust_methylation_base('A', 'G', 2, true), 'G');

        // Non-collapsing case: passthrough
        assert_eq!(adjust_methylation_base('T', 'A', 1, true), 'T');
    }

    #[test]
    fn test_mismatch_key_equality() {
        let key1 = MismatchKey {
            mismatch_type: "A>G".to_string(),
            read_position: 10,
            read_num: 1,
        };

        let key2 = MismatchKey {
            mismatch_type: "A>G".to_string(),
            read_position: 10,
            read_num: 1,
        };

        let key3 = MismatchKey {
            mismatch_type: "A>G".to_string(),
            read_position: 10,
            read_num: 2, // Different read number
        };

        assert_eq!(key1, key2);
        assert_ne!(key1, key3);
    }

    #[test]
    fn test_compare_and_count() {
        let header = Header::new();
        let header_view = HeaderView::from_header(&header);

        // Create a test record
        let sam_line: &[u8] = b"read1\t0\t*\t101\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII";
        let record = Record::from_sam(&header_view, sam_line).unwrap();

        let ref_seq: &[u8] = b"AGGAACGTAC"; // Has mismatch at position 2: read has G, ref has G (actually match at 2, mismatch at 1)
        let mut local_counts = HashMap::new();
        let mut genomic_region_counts: HashMap<GenomicMismatchKey, GenomicMismatchValue> =
            HashMap::new();

        // Test compare_and_count
        let config = ProcessingConfig {
            softclip_threshold: 0.0,
            min_base_quality: 20,
            is_methylation: false,
            mode_len: 0,
            min_map_quality: 0,
            required_flags: 0,
            filter_flags: 0,
            excl_flags: 0,
            use_insert_mode: false,
            position_mode: PositionMode::Read,
            overlap_mode: OverlapMode::Cut,
            min_fragment_length: 0,
            max_fragment_length: usize::MAX,
            min_read_position: 0,
            max_read_position: usize::MAX,
        };
        let seq = record.seq();
        let read_ctx = ReadContext {
            seq: &seq,
            qual: record.qual(),
            ref_seq,
            is_reverse: false,
            read_num: 1,
        };
        compare_and_count(
            &read_ctx,
            0, // read position
            0, // genome position
            &config,
            &mut local_counts,
            Some(&mut genomic_region_counts),
            "chr1",
        );

        // Should have one entry in counts
        assert_eq!(local_counts.len(), 1);
    }

    /// A site's supporting reads count every read; distinct_read_positions only
    /// counts distinct (type, read position, read number) keys, so it saturates.
    #[test]
    fn test_genomic_site_counts_reads_and_distinct_read_positions_separately() {
        let header = Header::new();
        let header_view = HeaderView::from_header(&header);
        let record = Record::from_sam(
            &header_view,
            b"r\t0\t*\t1\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII",
        )
        .unwrap();
        let seq = record.seq();
        // Reference G at genome position 1; the read has C at read positions 1 and 5.
        let ref_seq: &[u8] = b"AGGAACGTAC";
        let read_ctx = ReadContext {
            seq: &seq,
            qual: record.qual(),
            ref_seq,
            is_reverse: false,
            read_num: 1,
        };
        let config = ProcessingConfig {
            softclip_threshold: 0.0,
            min_base_quality: 0,
            is_methylation: false,
            mode_len: 10,
            min_map_quality: 0,
            required_flags: 0,
            filter_flags: 0,
            excl_flags: 0,
            use_insert_mode: false,
            position_mode: PositionMode::Read,
            overlap_mode: OverlapMode::Cut,
            min_fragment_length: 0,
            max_fragment_length: usize::MAX,
            min_read_position: 0,
            max_read_position: usize::MAX,
        };
        let mut local_counts = HashMap::new();
        let mut genomic: HashMap<GenomicMismatchKey, GenomicMismatchValue> = HashMap::new();
        let key = GenomicMismatchKey {
            chromosome: "chr1".to_string(),
            mismatch_type: "G>C".to_string(),
            genomic_position: 1,
        };

        // Two reads supporting the site from the same read position: 2 reads, 1 position.
        for _ in 0..2 {
            compare_and_count(
                &read_ctx,
                1,
                1,
                &config,
                &mut local_counts,
                Some(&mut genomic),
                "chr1",
            );
        }
        assert_eq!(genomic[&key].supporting_reads, 2);
        assert_eq!(genomic[&key].distinct_read_positions(), 1);

        // A third read supporting it from another read position adds both.
        compare_and_count(
            &read_ctx,
            5,
            1,
            &config,
            &mut local_counts,
            Some(&mut genomic),
            "chr1",
        );
        assert_eq!(genomic[&key].supporting_reads, 3);
        assert_eq!(genomic[&key].distinct_read_positions(), 2);

        // Merging another region's view of the same site sums reads and unions positions.
        let mut merged = genomic[&key].clone();
        merged.merge(genomic[&key].clone());
        assert_eq!(merged.supporting_reads, 6);
        assert_eq!(merged.distinct_read_positions(), 2);
    }

    #[test]
    fn test_create_mismatch_key() {
        let ref_seq: &[u8] = b"GCGTACGTAC";

        let header = Header::new();
        let header_view = HeaderView::from_header(&header);
        let sam_line: &[u8] = b"read1\t0\t*\t1\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII";
        let record = Record::from_sam(&header_view, sam_line).unwrap();

        let config = ProcessingConfig {
            softclip_threshold: 0.0,
            min_base_quality: 0,
            is_methylation: false,
            mode_len: 10,
            min_map_quality: 0,
            required_flags: 0,
            filter_flags: 0,
            excl_flags: 0,
            use_insert_mode: false,
            position_mode: PositionMode::Read,
            overlap_mode: OverlapMode::Cut,
            min_fragment_length: 0,
            max_fragment_length: usize::MAX,
            min_read_position: 0,
            max_read_position: usize::MAX,
        };
        let seq = record.seq();
        let read_ctx = ReadContext {
            seq: &seq,
            qual: record.qual(),
            ref_seq,
            is_reverse: false,
            read_num: 1,
        };
        // Test creating a mismatch key for position 0 (forward strand, no methylation)
        let key = create_mismatch_key(
            'A', // read base
            'G', // ref base
            0,   // read position
            &read_ctx, &config,
        );

        assert_eq!(key.mismatch_type, "G>A");
        // 1-based read-mode axis position, the same one tasmanian-mismatch reports.
        assert_eq!(key.read_position, 1);
        assert_eq!(key.read_num, 1);
    }

    #[test]
    fn test_get_overlap_region() {
        let header = Header::new();
        let header_view = HeaderView::from_header(&header);

        // Create two overlapping reads
        // Read1: pos 100 (1-based=101), 20M (covers 100-119 in 0-based)
        let sam_line1: &[u8] =
            b"read1\t99\t*\t101\t60\t20M\t*\t111\t30\tACGTACGTACGTACGTACGT\tIIIIIIIIIIIIIIIIIIII";
        let read1 = Record::from_sam(&header_view, sam_line1).unwrap();

        // Read2: pos 110 (1-based=111), 20M (covers 110-129 in 0-based)
        // This overlaps with read1 from position 110 to 119 (10 bases)
        let sam_line2: &[u8] =
            b"read1\t147\t*\t111\t60\t20M\t*\t101\t-30\tTGCATGCATGCATGCATGCA\tIIIIIIIIIIIIIIIIIIII";
        let read2 = Record::from_sam(&header_view, sam_line2).unwrap();

        // Create ReadInfo structs
        let info1 = ReadInfo {
            tid: read1.tid(),
            pos: read1.pos(),
        };
        let info2 = ReadInfo {
            tid: read2.tid(),
            pos: read2.pos(),
        };

        let overlap = get_overlap_region(&info1, &info2, &read1, &read2);

        // Should have overlap from 110 to 120 (exclusive end)
        assert!(overlap.is_some(), "Expected reads to overlap");
        let (start, end) = overlap.unwrap();
        assert_eq!(start, 110);
        assert_eq!(end, 120); // Exclusive end position
    }

    #[test]
    fn test_normalize_mismatch_counts_grouped_by_ref_base() {
        let mut counts: HashMap<InsertKey, usize> = HashMap::new();

        // Group 1: read 1, reference order 1, position 10, ref base C
        counts.insert(
            InsertKey {
                base_change: "C>A".to_string(),
                read_num: 1,
                base_position: 10,
                reference_order: ReferenceOrder::First,
            },
            2,
        );
        counts.insert(
            InsertKey {
                base_change: "C>T".to_string(),
                read_num: 1,
                base_position: 10,
                reference_order: ReferenceOrder::First,
            },
            3,
        );
        counts.insert(
            InsertKey {
                base_change: "C>C".to_string(),
                read_num: 1,
                base_position: 10,
                reference_order: ReferenceOrder::First,
            },
            5,
        );

        // Group 2: same location metadata but ref base T (separate denominator)
        counts.insert(
            InsertKey {
                base_change: "T>A".to_string(),
                read_num: 1,
                base_position: 10,
                reference_order: ReferenceOrder::First,
            },
            4,
        );
        counts.insert(
            InsertKey {
                base_change: "T>T".to_string(),
                read_num: 1,
                base_position: 10,
                reference_order: ReferenceOrder::First,
            },
            6,
        );

        let normalized = normalize_mismatch_counts(&counts);

        let c_to_t = InsertKey {
            base_change: "C>T".to_string(),
            read_num: 1,
            base_position: 10,
            reference_order: ReferenceOrder::First,
        };
        let c_to_a = InsertKey {
            base_change: "C>A".to_string(),
            read_num: 1,
            base_position: 10,
            reference_order: ReferenceOrder::First,
        };
        let t_to_a = InsertKey {
            base_change: "T>A".to_string(),
            read_num: 1,
            base_position: 10,
            reference_order: ReferenceOrder::First,
        };

        // C group denominator: 2 + 3 + 5 = 10.0
        // T group denominator: 4 + 6 = 10.0
        assert!((normalized[&c_to_t] - (3.0 / 10.0)).abs() < 1e-9);
        assert!((normalized[&c_to_a] - (2.0 / 10.0)).abs() < 1e-9);
        assert!((normalized[&t_to_a] - (4.0 / 10.0)).abs() < 1e-9);
    }

    #[test]
    fn test_normalize_mismatch_counts_separates_read_number() {
        let mut counts: HashMap<InsertKey, usize> = HashMap::new();

        counts.insert(
            InsertKey {
                base_change: "C>T".to_string(),
                read_num: 1,
                base_position: 7,
                reference_order: ReferenceOrder::First,
            },
            4,
        );
        counts.insert(
            InsertKey {
                base_change: "C>C".to_string(),
                read_num: 1,
                base_position: 7,
                reference_order: ReferenceOrder::First,
            },
            6,
        );

        counts.insert(
            InsertKey {
                base_change: "C>T".to_string(),
                read_num: 2,
                base_position: 7,
                reference_order: ReferenceOrder::First,
            },
            1,
        );
        counts.insert(
            InsertKey {
                base_change: "C>C".to_string(),
                read_num: 2,
                base_position: 7,
                reference_order: ReferenceOrder::First,
            },
            3,
        );

        let normalized = normalize_mismatch_counts(&counts);

        let r1_c_to_t = InsertKey {
            base_change: "C>T".to_string(),
            read_num: 1,
            base_position: 7,
            reference_order: ReferenceOrder::First,
        };
        let r2_c_to_t = InsertKey {
            base_change: "C>T".to_string(),
            read_num: 2,
            base_position: 7,
            reference_order: ReferenceOrder::First,
        };

        // R1 C group denominator: 4 + 6 = 10.0
        // R2 C group denominator: 1 + 3 = 4.0
        assert!((normalized[&r1_c_to_t] - (4.0 / 10.0)).abs() < 1e-9);
        assert!((normalized[&r2_c_to_t] - (1.0 / 4.0)).abs() < 1e-9);
    }

    #[test]
    fn test_process_overlap_region() {
        // Use a named contig so records aren't treated as unmapped.
        let mut header = Header::new();
        let mut sq = HeaderRecord::new(b"SQ");
        sq.push_tag(b"SN", "chr1");
        sq.push_tag(b"LN", 1000);
        header.push_record(&sq);
        let header_view = HeaderView::from_header(&header);

        // Read1: forward, positions 1-10 (0-based 0-9).
        let read1 = Record::from_sam(
            &header_view,
            b"read1\t99\tchr1\t1\t60\t10M\t=\t6\t15\tACGTACGTAC\tIIIIIIIIII",
        )
        .unwrap();
        // Read2: reverse, positions 6-15 (0-based 5-14). Overlaps read1 at 5-9.
        let read2 = Record::from_sam(
            &header_view,
            b"read1\t147\tchr1\t6\t60\t10M\t=\t1\t-15\tGTACGTACGT\tIIIIIIIIII",
        )
        .unwrap();

        let mut reference_genome = HashMap::new();
        reference_genome.insert("chr1".to_string(), b"ACGTACGTACGTACGTACGT".to_vec());

        let mut tid_to_name = HashMap::new();
        tid_to_name.insert(0i32, "chr1".to_string());

        let mut local_counts = HashMap::new();
        let mut inconsistency_counts = HashMap::new();

        let context = ProcessingContext {
            reference: &reference_genome,
            tid_to_name: &tid_to_name,
            bed_intervals: &[],
        };
        let config = ProcessingConfig {
            softclip_threshold: 0.0,
            min_base_quality: 0,
            is_methylation: false,
            mode_len: 10,
            min_map_quality: 0,
            required_flags: 0,
            filter_flags: 0,
            excl_flags: 0,
            use_insert_mode: false,
            position_mode: PositionMode::Read,
            overlap_mode: OverlapMode::Cut,
            min_fragment_length: 0,
            max_fragment_length: usize::MAX,
            min_read_position: 0,
            max_read_position: usize::MAX,
        };

        // Overlap region [5, 10): 5 bases shared by both reads.
        process_overlap_region(
            &read1,
            &read2,
            (5, 10),
            &mut local_counts,
            &mut inconsistency_counts,
            &context,
            &config,
        );

        // Both reads covered positions 5-9; mismatch counts must be non-empty.
        assert!(local_counts.values().sum::<usize>() > 0);
    }

    #[allow(clippy::assertions_on_constants)]
    #[test]
    fn test_process_record_unmapped() {
        // Create header
        let header = Header::new();
        let header_view = HeaderView::from_header(&header);

        // Create a simple record - just verify it doesn't panic
        let sam_line: &[u8] = b"read1\t0\t*\t1\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII\tMD:Z:5A4";
        let record = Record::from_sam(&header_view, sam_line).unwrap();

        let mut reference_genome = HashMap::new();
        reference_genome.insert("*".to_string(), b"ACGTAAGCAC".to_vec());

        let mut tid_to_name = HashMap::new();
        tid_to_name.insert(-1i32, "*".to_string());

        let mut local_counts = HashMap::new();

        let context = ProcessingContext {
            reference: &reference_genome,
            tid_to_name: &tid_to_name,
            bed_intervals: &[],
        };
        let config = ProcessingConfig {
            softclip_threshold: 0.0,
            min_base_quality: 20,
            is_methylation: false,
            mode_len: 150,
            min_map_quality: 0,
            required_flags: 0,
            filter_flags: 0,
            excl_flags: 0,
            use_insert_mode: false,
            position_mode: PositionMode::Read,
            overlap_mode: OverlapMode::Cut,
            min_fragment_length: 0,
            max_fragment_length: usize::MAX,
            min_read_position: 0,
            max_read_position: usize::MAX,
        };

        // Just verify the function runs without panicking
        process_record(
            &record,
            &mut local_counts,
            None, // no genomic counts
            &context,
            &config,
            None, // no genomic depth
        );

        // Function completed successfully (unmapped reads may result in no counts)
        assert!(true);
    }

    #[test]
    fn test_parse_md_tag_basic() {
        // MD: 5A4 means 5 matches, A mismatch, 4 matches
        let (mismatches, matches) = parse_md_tag("5A4", "test_read");

        assert_eq!(mismatches.len(), 1);
        assert_eq!(mismatches[0], (5, 'A'));

        assert_eq!(matches.len(), 2);
        assert_eq!(matches[0], (0, 5));
        assert_eq!(matches[1], (6, 4));
    }

    #[test]
    fn test_parse_md_tag_with_deletion() {
        // MD: 3^AC5 means 3 matches, AC deleted, 5 matches
        let (mismatches, matches) = parse_md_tag("3^AC5", "test_read");

        assert_eq!(mismatches.len(), 0); // Deletions don't create mismatches
        assert_eq!(matches.len(), 2);
        assert_eq!(matches[0], (0, 3));
        assert_eq!(matches[1], (3, 5));
    }

    #[test]
    fn test_parse_md_tag_complex() {
        // MD: 2A3T4 means 2 matches, A mismatch, 3 matches, T mismatch, 4 matches
        let (mismatches, matches) = parse_md_tag("2A3T4", "test_read");

        assert_eq!(mismatches.len(), 2);
        assert_eq!(mismatches[0], (2, 'A'));
        assert_eq!(mismatches[1], (6, 'T'));

        assert_eq!(matches.len(), 3);
        assert_eq!(matches[0], (0, 2));
        assert_eq!(matches[1], (3, 3));
        assert_eq!(matches[2], (7, 4));
    }

    #[test]
    fn test_parse_md_tag_only_matches() {
        // MD: 10 means 10 matches only
        let (mismatches, matches) = parse_md_tag("10", "test_read");

        assert_eq!(mismatches.len(), 0);
        assert_eq!(matches.len(), 1);
        assert_eq!(matches[0], (0, 10));
    }

    #[test]
    fn test_position_overlaps_intervals() {
        let intervals = vec![
            BedInterval {
                start: 100,
                end: 200,
            },
            BedInterval {
                start: 300,
                end: 400,
            },
        ];

        // Position within first interval
        assert!(position_overlaps_intervals(&intervals, 150));

        // Position at interval boundary (inclusive start)
        assert!(position_overlaps_intervals(&intervals, 100));

        // Position at interval boundary (exclusive end)
        assert!(!position_overlaps_intervals(&intervals, 200));

        // Position between intervals
        assert!(!position_overlaps_intervals(&intervals, 250));

        // Position in second interval
        assert!(position_overlaps_intervals(&intervals, 350));
    }

    #[test]
    fn test_position_overlaps_intervals_empty() {
        let intervals: Vec<BedInterval> = vec![];

        // Empty intervals should return false
        assert!(!position_overlaps_intervals(&intervals, 150));
    }

    #[test]
    fn test_load_reference_genome() {
        // Create a temporary FASTA file
        let fasta_path = "test_reference.fa";
        let fasta_content = ">chr1\nACGTACGTACGT\n>chr2\nGGCCTTAA\n";

        std::fs::write(fasta_path, fasta_content).unwrap();

        let reference = load_reference_genome(fasta_path);

        // Verify contents
        assert!(reference.contains_key("chr1"));
        assert!(reference.contains_key("chr2"));

        let chr1_seq = reference.get("chr1").unwrap();
        assert_eq!(chr1_seq.len(), 12);
        assert_eq!(&chr1_seq[0..4], b"ACGT");

        let chr2_seq = reference.get("chr2").unwrap();
        assert_eq!(chr2_seq.len(), 8);
        assert_eq!(&chr2_seq[0..4], b"GGCC");

        // Clean up
        std::fs::remove_file(fasta_path).unwrap();
    }

    #[test]
    fn test_load_reference_genome_uppercases_soft_masked_bases() {
        // hg19/hg38 soft-mask repeats in lowercase; the per-base lookups only
        // accept A/C/G/T, so the loader must uppercase or those bases are skipped.
        let fasta_path = "test_reference_softmasked.fa";
        std::fs::write(fasta_path, ">chr1\nACGTacgtnN\n").unwrap();

        let reference = load_reference_genome(fasta_path);
        assert_eq!(reference.get("chr1").unwrap().as_slice(), b"ACGTACGTNN");

        std::fs::remove_file(fasta_path).unwrap();
    }

    #[test]
    fn test_load_reference_genome_multiline_sequence() {
        // Create a FASTA with sequences spanning multiple lines
        let fasta_path = "test_reference_multiline.fa";
        let fasta_content = ">chr1\nACGT\nACGT\nACGT\n>chr2\nGG\nCC\n";

        std::fs::write(fasta_path, fasta_content).unwrap();

        let reference = load_reference_genome(fasta_path);

        assert!(reference.contains_key("chr1"));
        let chr1_seq = reference.get("chr1").unwrap();
        assert_eq!(chr1_seq.len(), 12); // 4+4+4

        assert!(reference.contains_key("chr2"));
        let chr2_seq = reference.get("chr2").unwrap();
        assert_eq!(chr2_seq.len(), 4); // 2+2

        // Clean up
        std::fs::remove_file(fasta_path).unwrap();
    }

    #[test]
    fn test_parse_bed_file() {
        // Create a temporary BED file
        let bed_path = "test.bed";
        let bed_content = "chr1\t100\t200\nchromosome2\t500\t600\nchr3\t1000\t1500\n";

        std::fs::write(bed_path, bed_content).unwrap();

        let bed_regions = parse_bed_file(bed_path).unwrap();

        // Verify structure
        assert!(bed_regions.contains_key("chr1"));
        assert!(bed_regions.contains_key("chromosome2"));
        assert!(bed_regions.contains_key("chr3"));

        let chr1_intervals = bed_regions.get("chr1").unwrap();
        assert_eq!(chr1_intervals.len(), 1);
        assert_eq!(chr1_intervals[0].start, 100);
        assert_eq!(chr1_intervals[0].end, 200);

        let chr2_intervals = bed_regions.get("chromosome2").unwrap();
        assert_eq!(chr2_intervals.len(), 1);
        assert_eq!(chr2_intervals[0].start, 500);
        assert_eq!(chr2_intervals[0].end, 600);

        // Clean up
        std::fs::remove_file(bed_path).unwrap();
    }

    #[test]
    fn test_parse_bed_file_multiple_regions_same_contig() {
        // Create a BED file with multiple regions on the same contig
        let bed_path = "test_multi.bed";
        let bed_content = "chr1\t100\t200\nchr1\t300\t400\nchr1\t1000\t1500\n";

        std::fs::write(bed_path, bed_content).unwrap();

        let bed_regions = parse_bed_file(bed_path).unwrap();

        let chr1_intervals = bed_regions.get("chr1").unwrap();
        assert_eq!(chr1_intervals.len(), 3);
        assert_eq!(chr1_intervals[0].start, 100);
        assert_eq!(chr1_intervals[1].start, 300);
        assert_eq!(chr1_intervals[2].start, 1000);

        // Clean up
        std::fs::remove_file(bed_path).unwrap();
    }

    #[test]
    fn test_parse_bed_file_overlapping_and_nested_intervals() {
        // Create a BED file with overlapping and nested regions on the same contig
        let bed_path = "test_overlap.bed";
        let bed_content = "chr1\t10\t100\nchr1\t20\t30\nchr1\t90\t120\nchr1\t130\t140\n";

        std::fs::write(bed_path, bed_content).unwrap();

        let bed_regions = parse_bed_file(bed_path).unwrap();

        let chr1_intervals = bed_regions.get("chr1").unwrap();
        // Intervals: [10, 100) and [20, 30) overlap. Also [90, 120) overlaps with [10, 100).
        // So [10, 100), [20, 30), and [90, 120) should merge into [10, 120).
        // [130, 140) does not overlap.
        // We should end up with two intervals: [10, 120) and [130, 140).
        assert_eq!(chr1_intervals.len(), 2);
        assert_eq!(chr1_intervals[0].start, 10);
        assert_eq!(chr1_intervals[0].end, 120);
        assert_eq!(chr1_intervals[1].start, 130);
        assert_eq!(chr1_intervals[1].end, 140);

        // Verify that position_overlaps_intervals works correctly on these merged intervals.
        assert!(position_overlaps_intervals(chr1_intervals, 50));
        assert!(position_overlaps_intervals(chr1_intervals, 119));
        assert!(!position_overlaps_intervals(chr1_intervals, 120));
        assert!(position_overlaps_intervals(chr1_intervals, 135));

        // Clean up
        std::fs::remove_file(bed_path).unwrap();
    }

    #[allow(clippy::assertions_on_constants)]
    #[test]
    fn test_process_single_record() {
        let header = Header::new();
        let header_view = HeaderView::from_header(&header);

        let sam_line: &[u8] = b"read1\t0\t*\t1\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII";
        let record = Record::from_sam(&header_view, sam_line).unwrap();

        let mut reference_genome = HashMap::new();
        reference_genome.insert("*".to_string(), b"ACGTACGTAC".to_vec());

        let mut tid_to_name = HashMap::new();
        tid_to_name.insert(-1i32, "*".to_string());

        let mut region_counts = HashMap::new();
        let mut genomic_region_counts = HashMap::new();
        let mut genomic_position_depth = HashMap::new();

        let context = ProcessingContext {
            reference: &reference_genome,
            tid_to_name: &tid_to_name,
            bed_intervals: &[] as &[BedInterval],
        };

        let config = ProcessingConfig {
            softclip_threshold: 0.66,
            min_base_quality: 20,
            is_methylation: false,
            mode_len: 0,
            min_map_quality: 0,
            required_flags: 0,
            filter_flags: 0,
            excl_flags: 0,
            use_insert_mode: false,
            position_mode: PositionMode::Read,
            overlap_mode: OverlapMode::Cut,
            min_fragment_length: 0,
            max_fragment_length: usize::MAX,
            min_read_position: 0,
            max_read_position: usize::MAX,
        };

        // Should not panic
        process_single_record(
            &record,
            &mut region_counts,
            &mut genomic_region_counts,
            &mut genomic_position_depth,
            &context,
            config,
        );

        // Verify it completed successfully
        assert!(true);
    }

    #[allow(clippy::assertions_on_constants)]
    #[test]
    fn test_process_paired_reads_with_overlap() {
        let header = Header::new();
        let header_view = HeaderView::from_header(&header);

        // Read1: pos 100, 20M
        let sam_line1: &[u8] =
            b"read1\t99\t*\t101\t60\t20M\t*\t111\t30\tACGTACGTACGTACGTACGT\tIIIIIIIIIIIIIIIIIIII";
        let read1 = Record::from_sam(&header_view, sam_line1).unwrap();

        // Read2: pos 110, 20M (overlaps with read1)
        let sam_line2: &[u8] =
            b"read1\t147\t*\t111\t60\t20M\t*\t101\t-30\tTGCATGCATGCATGCATGCA\tIIIIIIIIIIIIIIIIIIII";
        let read2 = Record::from_sam(&header_view, sam_line2).unwrap();

        let mut reference_genome = HashMap::new();
        reference_genome.insert(
            "*".to_string(),
            b"ACGTACGTACGTACGTACGTACGTACGTACGT".to_vec(),
        );

        let mut tid_to_name = HashMap::new();
        tid_to_name.insert(-1i32, "*".to_string());

        let mut local_counts = HashMap::new();
        let mut overlap_counts = HashMap::new();
        let mut inconsistency_counts = HashMap::new();
        let mut genomic_counts = HashMap::new();
        let mut genomic_depth = HashMap::new();

        let context = ProcessingContext {
            reference: &reference_genome,
            tid_to_name: &tid_to_name,
            bed_intervals: &[],
        };

        let config = ProcessingConfig {
            softclip_threshold: 0.66,
            min_base_quality: 20,
            is_methylation: false,
            mode_len: 0,
            min_map_quality: 0,
            required_flags: 0,
            filter_flags: 0,
            excl_flags: 0,
            use_insert_mode: false,
            position_mode: PositionMode::Read,
            overlap_mode: OverlapMode::Cut,
            min_fragment_length: 0,
            max_fragment_length: usize::MAX,
            min_read_position: 0,
            max_read_position: usize::MAX,
        };

        let mut counts = OverlapCounts {
            local_counts: &mut local_counts,
            overlap_counts: &mut overlap_counts,
            inconsistency_counts: &mut inconsistency_counts,
            opportunity_counts: None,
            genomic_counts: Some(&mut genomic_counts),
            genomic_depth: Some(&mut genomic_depth),
        };

        // Should not panic
        process_paired_reads_with_overlap(
            &read1,
            &read2,
            (110, 120), // overlap (start, end)
            &mut counts,
            &context,
            config,
        );

        assert!(true);
    }

    #[allow(clippy::assertions_on_constants)]
    #[test]
    fn test_rescale_phred_scores() {
        let header = Header::new();
        let header_view = HeaderView::from_header(&header);

        let sam_line: &[u8] = b"read1\t0\t*\t1\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII";
        let mut record = Record::from_sam(&header_view, sam_line).unwrap();

        let mut reference_genome = HashMap::new();
        reference_genome.insert("*".to_string(), b"ACGTACGTAC".to_vec());

        let mut tid_to_name = HashMap::new();
        tid_to_name.insert(-1i32, "*".to_string());

        let rescaling_matrix = HashMap::new(); // Empty rescaling matrix

        // Should not panic
        rescale_phred_scores(
            &mut record,
            &reference_genome,
            &tid_to_name,
            &rescaling_matrix,
            10,
        );

        assert!(true);
    }

    /// Matrix positions follow the read's 5'->3' axis, so a reverse-strand read's
    /// BAM index must be flipped before lookup (regression: it was used raw).
    #[test]
    fn test_rescale_phred_scores_uses_read_axis_for_both_strands() {
        let header = Header::new();
        let header_view = HeaderView::from_header(&header);
        let mut reference_genome = HashMap::new();
        // BAM index 1: reference G, read C.
        reference_genome.insert("*".to_string(), b"AGGTACGTAC".to_vec());
        let mut tid_to_name = HashMap::new();
        tid_to_name.insert(-1i32, "*".to_string());

        let rescale = |flag: u16, matrix: &HashMap<(u8, u16, char, char), f32>| {
            let sam = format!("read1\t{flag}\t*\t1\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII");
            let mut record = Record::from_sam(&header_view, sam.as_bytes()).unwrap();
            rescale_phred_scores(&mut record, &reference_genome, &tid_to_name, matrix, 10);
            record.qual()[1]
        };

        // Forward read: BAM index 1 is read-axis position 2, bases G>C as-is.
        let mut fwd = HashMap::new();
        fwd.insert((1, 2u16, 'G', 'C'), 0.5f32);
        assert_eq!(rescale(0, &fwd), 20);

        // Reverse read: BAM index 1 is read-axis position 9, bases complemented (C>G).
        let mut rev = HashMap::new();
        rev.insert((1, 9u16, 'C', 'G'), 0.5f32);
        assert_eq!(rescale(16, &rev), 20);

        // The raw BAM index (old behaviour) must no longer match for a reverse read.
        let mut raw = HashMap::new();
        raw.insert((1, 2u16, 'C', 'G'), 0.5f32);
        assert_eq!(rescale(16, &raw), 40);
    }

    #[allow(clippy::assertions_on_constants)]
    #[test]
    fn test_rescale_phred_scores_with_scaling_factors() {
        let header = Header::new();
        let header_view = HeaderView::from_header(&header);

        let sam_line: &[u8] = b"read1\t0\t*\t1\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII";
        let mut record = Record::from_sam(&header_view, sam_line).unwrap();

        let mut reference_genome = HashMap::new();
        reference_genome.insert("*".to_string(), b"AGGAACGTAC".to_vec());

        let mut tid_to_name = HashMap::new();
        tid_to_name.insert(-1i32, "*".to_string());

        // Create rescaling matrix with one scaling factor
        // (read_num, read_pos, ref_base, read_base) -> scaling_factor
        let mut rescaling_matrix = HashMap::new();
        rescaling_matrix.insert((1, 1u16, 'G', 'C'), 0.8f32);

        // Should not panic
        rescale_phred_scores(
            &mut record,
            &reference_genome,
            &tid_to_name,
            &rescaling_matrix,
            10,
        );

        assert!(true);
    }

    #[test]
    fn test_filter_bed_for_region() {
        // Create a BED file
        let bed_path = "test_filter.bed";
        let bed_content = "chr1\t100\t200\nchr1\t500\t600\nchr2\t1000\t1500\n";

        std::fs::write(bed_path, bed_content).unwrap();
        let bed_regions = parse_bed_file(bed_path).unwrap();

        // Filter for chr1 with range 0-400
        let filtered = filter_bed_for_region(&bed_regions, "chr1", 0, 400);

        assert_eq!(filtered.len(), 1);
        assert_eq!(filtered[0].start, 100);
        assert_eq!(filtered[0].end, 200);

        // Filter for chr1 with range 0-601 (includes second region)
        let filtered2 = filter_bed_for_region(&bed_regions, "chr1", 0, 601);
        assert_eq!(filtered2.len(), 2);

        // Clean up
        std::fs::remove_file(bed_path).unwrap();
    }

    #[test]
    fn test_filter_bed_for_region_no_overlap() {
        // Create a BED file
        let bed_path = "test_filter_no_overlap.bed";
        let bed_content = "chr1\t100\t200\nchr1\t500\t600\n";

        std::fs::write(bed_path, bed_content).unwrap();
        let bed_regions = parse_bed_file(bed_path).unwrap();

        // Filter for chr1 with range 1000-2000 (no overlap)
        let filtered = filter_bed_for_region(&bed_regions, "chr1", 1000, 2000);
        assert_eq!(filtered.len(), 0);

        // Clean up
        std::fs::remove_file(bed_path).unwrap();
    }

    #[test]
    fn test_mask_reference_with_bed() {
        let mut reference_genome = HashMap::new();
        reference_genome.insert("chr1".to_string(), b"ACGTACGTACGT".to_vec());

        let bed_path = "test_mask.bed";
        let bed_content = "chr1\t4\t8\n";
        std::fs::write("test_mask.bed", bed_content).unwrap();
        let bed_regions = parse_bed_file(bed_path).unwrap();

        let masked_count = mask_reference_with_bed(&mut reference_genome, &bed_regions);

        assert_eq!(masked_count, 4);
        let masked_seq = reference_genome.get("chr1").unwrap();
        assert_eq!(masked_seq, b"ACGTNNNNACGT");

        std::fs::remove_file(bed_path).unwrap();
    }

    #[test]
    fn test_write_potential_variants_tsv_writes_header_and_rows() {
        let mut genomic_counts = HashMap::new();
        genomic_counts.insert(
            GenomicMismatchKey {
                chromosome: "chr1".to_string(),
                mismatch_type: "A>G".to_string(),
                genomic_position: 42,
            },
            SiteCounts {
                supporting_reads: 3,
                depth: 10,
                distinct_read_positions: 2,
            },
        );
        genomic_counts.insert(
            GenomicMismatchKey {
                chromosome: "chr2".to_string(),
                mismatch_type: "INVALID".to_string(),
                genomic_position: 7,
            },
            SiteCounts {
                supporting_reads: 1,
                depth: 2,
                distinct_read_positions: 1,
            },
        );

        let output_path = "test_potential_variants.tsv";
        write_potential_variants_tsv(&genomic_counts, output_path).unwrap();

        let output = std::fs::read_to_string(output_path).unwrap();
        assert!(output.contains(
            "chromosome\tposition\treference_base\tmismatch_base\tcount\tdepth\tdistinct_read_positions"
        ));
        assert!(output.contains("chr1\t42\tA\tG\t3\t10\t2"));
        assert!(!output.contains("chr2\t7"));

        std::fs::remove_file(output_path).unwrap();
    }

    #[test]
    fn test_write_inconsistencies_tsv_sorts_rows() {
        let mut inconsistency_counts = HashMap::new();
        inconsistency_counts.insert(
            InconsistencyKey {
                discordance_type: "R1:C_R2:T".to_string(),
                read1_position: 8,
                read2_position: 5,
            },
            2,
        );
        inconsistency_counts.insert(
            InconsistencyKey {
                discordance_type: "R1:A_R2:G".to_string(),
                read1_position: 3,
                read2_position: 9,
            },
            4,
        );

        let output_path = "test_inconsistencies.tsv";
        write_inconsistencies_tsv(&inconsistency_counts, output_path).unwrap();

        let output = std::fs::read_to_string(output_path).unwrap();
        let lines: Vec<&str> = output.lines().collect();

        assert_eq!(
            lines[0],
            "r1_position\tr2_position\tdiscordance_type\tcount"
        );
        assert_eq!(lines[1], "3\t9\tR1:A_R2:G\t4");
        assert_eq!(lines[2], "8\t5\tR1:C_R2:T\t2");

        std::fs::remove_file(output_path).unwrap();
    }

    #[test]
    fn test_write_mismatch_discounts_tsv_sorts_rows() {
        let mut mismatch_discounts = HashMap::new();
        mismatch_discounts.insert(
            MismatchKey {
                mismatch_type: "G>A".to_string(),
                read_position: 12,
                read_num: 2,
            },
            7,
        );
        mismatch_discounts.insert(
            MismatchKey {
                mismatch_type: "A>G".to_string(),
                read_position: 4,
                read_num: 1,
            },
            3,
        );

        let output_path = "test_mismatch_discounts.tsv";
        write_mismatch_discounts_tsv(&mismatch_discounts, output_path).unwrap();

        let output = std::fs::read_to_string(output_path).unwrap();
        let lines: Vec<&str> = output.lines().collect();

        assert_eq!(
            lines[0],
            "mismatch_type\tread_num\tread_position\tdiscount_count"
        );
        assert_eq!(lines[1], "A>G\t1\t4\t3");
        assert_eq!(lines[2], "G>A\t2\t12\t7");

        std::fs::remove_file(output_path).unwrap();
    }

    #[test]
    fn test_load_discount_table_from_reader_parses_and_accumulates() {
        let input = "base_change\tread_num\tread_position\tdiscount_count\nC>T\t1\t42\t3\nC>T\t1\t42\t2\nA>G\t2\t7\t1\nbad\tline\n";
        let reader = Cursor::new(input.as_bytes());

        let discounts = load_discount_table_from_reader(reader).unwrap();

        let key1 = DiscountKey {
            base_change: "C>T".to_string(),
            read_num: 1,
            base_position: 42,
        };
        let key2 = DiscountKey {
            base_change: "A>G".to_string(),
            read_num: 2,
            base_position: 7,
        };

        assert_eq!(discounts.get(&key1), Some(&5));
        assert_eq!(discounts.get(&key2), Some(&1));
        assert_eq!(discounts.len(), 2);
    }

    #[test]
    fn test_load_rescaling_matrix_from_reader_skips_header_and_invalid_rows() {
        let input = "read_num\tposition\tref_base\tread_base\tscaling_factor\n1\t42\tC\tT\t0.5\nX\tbad\tZ\tY\tnope\n2\t7\tG\tA\t1.25\n";
        let reader = Cursor::new(input.as_bytes());

        let matrix = load_rescaling_matrix_from_reader(reader).unwrap();

        assert_eq!(matrix.get(&(1, 42, 'C', 'T')), Some(&0.5f32));
        assert_eq!(matrix.get(&(2, 7, 'G', 'A')), Some(&1.25f32));
        assert_eq!(matrix.len(), 2);
    }

    #[test]
    fn test_write_rescaling_matrix_output_emits_parseable_rows() {
        let mut counts: HashMap<InsertKey, usize> = HashMap::new();
        counts.insert(
            InsertKey {
                base_change: "A>T".to_string(),
                read_num: 1,
                base_position: 4,
                reference_order: ReferenceOrder::First,
            },
            3,
        );
        counts.insert(
            InsertKey {
                base_change: "A>A".to_string(),
                read_num: 1,
                base_position: 4,
                reference_order: ReferenceOrder::First,
            },
            7,
        );

        let output_path = "test_rescaling_matrix.tsv";
        write_rescaling_matrix_output(&counts, Some(output_path), DEFAULT_RESCALING_EDGE_BP)
            .unwrap();

        let matrix = load_rescaling_matrix(output_path).unwrap();
        assert!(matrix.contains_key(&(1, 4, 'A', 'T')));
        // Matches (A>A) aren't scaled -- rescale_phred_scores only looks up mismatches.
        assert!(!matrix.contains_key(&(1, 4, 'A', 'A')));
        assert_eq!(matrix.get(&(1, 4, 'A', 'T')), Some(&1.0f32));

        std::fs::remove_file(output_path).unwrap();
    }

    // ── print_position_table / print_main_output ────────────────────────────

    #[test]
    fn test_print_position_table_writes_expected_csv() {
        let mut position_map: HashMap<(u8, usize), HashMap<String, usize>> = HashMap::new();
        position_map
            .entry((1, 3))
            .or_default()
            .insert("A>G".to_string(), 2);
        position_map
            .entry((1, 3))
            .or_default()
            .insert("C>T".to_string(), 1);
        position_map
            .entry((2, 5))
            .or_default()
            .insert("C>T".to_string(), 3);

        let path = "test_print_position_table.csv";
        print_position_table(&position_map, Some(path)).unwrap();

        let contents = std::fs::read_to_string(path).unwrap();
        std::fs::remove_file(path).unwrap();

        // Columns are sorted; rows are sorted by (read, position).
        assert!(contents.starts_with("Read,Position,A>G,C>T\n"));
        assert!(contents.contains("1,3,2,1\n"));
        assert!(contents.contains("2,5,0,3\n"));
    }

    #[test]
    fn test_print_main_output_writes_expected_csv() {
        let mut position_map: HashMap<(u8, usize), HashMap<String, usize>> = HashMap::new();
        position_map
            .entry((1, 0))
            .or_default()
            .insert("G>T".to_string(), 5);

        let path = "test_print_main_output.csv";
        print_main_output(&position_map, Some(path)).unwrap();

        let contents = std::fs::read_to_string(path).unwrap();
        std::fs::remove_file(path).unwrap();

        assert!(contents.contains("G>T"));
        assert!(contents.contains("1,0,5\n"));
    }

    // ── methylation branches ────────────────────────────────────────────────

    #[test]
    fn test_adjust_methylation_base_read2_and_passthrough() {
        // Read 2, methylation mode: G>A collapses to G.
        assert_eq!(adjust_methylation_base('A', 'G', 2, true), 'G');
        // Read 2, non-G ref: passthrough.
        assert_eq!(adjust_methylation_base('A', 'A', 2, true), 'A');
        // Read 2, G ref, non-A read: passthrough.
        assert_eq!(adjust_methylation_base('C', 'G', 2, true), 'C');
    }

    #[test]
    fn test_adjust_methylation_base_branches() {
        // Read 2, G ref, A read → collapse to G.
        assert_eq!(adjust_methylation_base('A', 'G', 2, true), 'G');
        // Read 1, C ref, T read → collapse to C.
        assert_eq!(adjust_methylation_base('T', 'C', 1, true), 'C');
        // Read 1, default fallthrough (A ref, T read) → passthrough.
        assert_eq!(adjust_methylation_base('T', 'A', 1, true), 'T');
    }

    // ── processing helpers ──────────────────────────────────────────────────

    #[test]
    fn test_processing_position_helpers() {
        // insert_mode_read_position: non-stretch, first read.
        assert_eq!(
            insert_mode_read_position(ReferenceOrder::First, 0, 10, 10, false, None),
            Some(1)
        );
        assert_eq!(
            insert_mode_read_position(ReferenceOrder::First, 9, 10, 10, false, None),
            Some(10)
        );
        // second read, non-stretch.
        // read_pos=8 in a 10-base read (max=12): insert-facing end is at 2*12-9=15, external at 2*12-0=24.
        // Position 8 maps to 2*max_read_len - read_pos = 24 - 8 = 16.
        assert_eq!(
            insert_mode_read_position(ReferenceOrder::Second, 8, 10, 12, false, None),
            Some(23)
        );

        // insert mode skips bases of reads longer than the 2 * max_read_len axis (20 here).
        assert_eq!(
            insert_mode_read_position(ReferenceOrder::First, 19, 25, 10, false, None),
            Some(20)
        );
        assert_eq!(
            insert_mode_read_position(ReferenceOrder::First, 20, 25, 10, false, None),
            None
        );
        assert_eq!(
            insert_mode_read_position(ReferenceOrder::Second, 4, 25, 10, false, None),
            None
        );
        assert_eq!(
            insert_mode_read_position(ReferenceOrder::Second, 5, 25, 10, false, None),
            Some(1)
        );
        // stretch maps any read length onto the axis.
        assert_eq!(
            insert_mode_read_position(ReferenceOrder::First, 24, 25, 10, true, None),
            Some(10)
        );
        // Fragment shorter than the axis (100 < 2 * 150): both mates map a reference base by its offset
        // in the fragment, whatever their read position.
        let frag = |offset| Some(FragmentBase { offset, len: 100 });
        for order in [ReferenceOrder::First, ReferenceOrder::Second] {
            assert_eq!(
                insert_mode_read_position(order, 10, 100, 150, false, frag(10)),
                Some(11)
            );
            assert_eq!(
                insert_mode_read_position(order, 90, 100, 150, false, frag(90)),
                Some(291)
            );
        }
        // Overlapping mates that do not span the fragment (100 bp fragment, 76 bp reads): read 1's 3' end
        // at offset 75 lands near the axis end, next to read 2's 5' end, not mid-axis.
        assert_eq!(
            insert_mode_read_position(ReferenceOrder::First, 75, 76, 76, false, frag(75)),
            Some(128)
        );
        assert_eq!(
            insert_mode_read_position(ReferenceOrder::Second, 75, 76, 76, false, frag(99)),
            Some(152)
        );
        // Fragment at least as long as the axis: second read stays anchored at the axis end.
        assert_eq!(
            insert_mode_read_position(
                ReferenceOrder::Second,
                10,
                100,
                150,
                false,
                Some(FragmentBase {
                    offset: 210,
                    len: 300
                })
            ),
            Some(211)
        );
        // Stretch ignores the fragment.
        assert_eq!(
            insert_mode_read_position(ReferenceOrder::First, 24, 25, 10, true, frag(24)),
            Some(10)
        );

        // read_mode_read_position: forward, first half.
        assert_eq!(read_mode_read_position(2, 10, false, 10), Some(3));
        // forward, second half.
        assert_eq!(read_mode_read_position(7, 10, false, 10), Some(8));
        // reverse.
        assert_eq!(read_mode_read_position(2, 10, true, 10), Some(8));
        // reads longer than the axis keep 5 bases from each end of a 10-base axis.
        assert_eq!(read_mode_read_position(0, 25, false, 10), Some(1));
        assert_eq!(read_mode_read_position(4, 25, false, 10), Some(5));
        assert_eq!(read_mode_read_position(5, 25, false, 10), None);
        assert_eq!(read_mode_read_position(19, 25, false, 10), None);
        assert_eq!(read_mode_read_position(20, 25, false, 10), Some(6));
        assert_eq!(read_mode_read_position(24, 25, false, 10), Some(10));
        assert_eq!(read_mode_read_position(24, 25, true, 10), Some(1));
        assert_eq!(read_mode_read_position(0, 25, true, 10), Some(10));
        assert_eq!(read_mode_read_position(12, 25, true, 10), None);

        // base_position_for_mode with Read mode.
        let config = ProcessingConfig {
            softclip_threshold: 0.0,
            min_base_quality: 0,
            is_methylation: false,
            mode_len: 10,
            min_map_quality: 0,
            required_flags: 0,
            filter_flags: 0,
            excl_flags: 0,
            use_insert_mode: false,
            position_mode: PositionMode::Read,
            overlap_mode: OverlapMode::Cut,
            min_fragment_length: 0,
            max_fragment_length: usize::MAX,
            min_read_position: 0,
            max_read_position: usize::MAX,
        };
        let pos = base_position_for_mode(&config, 2, 10, false, ReferenceOrder::First, false, None);
        assert_eq!(pos, read_mode_read_position(2, 10, false, 10));
    }

    #[test]
    fn test_processing_parsing_and_identity_helpers() {
        // cigar_reference_span
        assert_eq!(cigar_reference_span("10M"), Some(10));
        assert_eq!(cigar_reference_span("5M2D3M"), Some(10));
        assert_eq!(cigar_reference_span("5M3I2M"), Some(7));
        assert_eq!(cigar_reference_span(""), Some(0));
        assert_eq!(cigar_reference_span("10?"), None);

        // softclip_identity
        use tasmanian_mismatch::SoftclipComparison;
        let comps = vec![
            SoftclipComparison {
                read_pos: 0,
                ref_pos: 0,
                read_base: 'A',
                ref_base: 'A',
            },
            SoftclipComparison {
                read_pos: 1,
                ref_pos: 1,
                read_base: 'C',
                ref_base: 'T',
            },
        ];
        assert!((softclip_identity(&comps).unwrap() - 0.5).abs() < 1e-9);
        assert!(softclip_identity(&[]).is_none());
    }

    #[test]
    fn test_build_base_change_modes() {
        // Non-methylation: simple strand-adjusted change.
        assert_eq!(build_base_change(1, 'C', 'T', false, false), "C>T");
        assert_eq!(build_base_change(1, 'A', 'G', true, false), "T>C");

        // Methylation: C>T on read 1 collapses to C>C.
        assert_eq!(build_base_change(1, 'C', 'T', false, true), "C>C");
        // Methylation: G>A on read 2 collapses to G>G.
        assert_eq!(build_base_change(2, 'G', 'A', false, true), "G>G");
        // Methylation, no collapse: A>G stays A>G.
        assert_eq!(build_base_change(1, 'A', 'G', false, true), "A>G");
    }

    #[test]
    fn test_processing_mate_and_overlap_helpers() {
        let mut header = Header::new();
        let mut sq = HeaderRecord::new(b"SQ");
        sq.push_tag(b"SN", "chr1");
        sq.push_tag(b"LN", 1000);
        header.push_record(&sq);
        let header_view = HeaderView::from_header(&header);

        let paired = Record::from_sam(
            &header_view,
            b"read1\t99\tchr1\t1\t60\t8M\t=\t5\t12\tACGTACGT\tIIIIIIII\tMC:Z:8M",
        )
        .unwrap();
        let no_mc = Record::from_sam(
            &header_view,
            b"read1\t99\tchr1\t1\t60\t8M\t=\t5\t12\tACGTACGT\tIIIIIIII",
        )
        .unwrap();
        let unpaired = Record::from_sam(
            &header_view,
            b"read1\t0\tchr1\t1\t60\t8M\t*\t0\t0\tACGTACGT\tIIIIIIII\tMC:Z:8M",
        )
        .unwrap();

        let mate_end = mc_mate_end(&paired).unwrap();
        assert_eq!(mate_end, 12);
        assert_eq!(overlap_interval(&paired, Some(mate_end)), Some((4, 8)));
        assert_eq!(estimated_fragment_length(&paired, Some(mate_end)), Some(12));

        assert_eq!(mc_mate_end(&no_mc), None);
        assert_eq!(mc_mate_end(&unpaired), None);
        assert_eq!(estimated_fragment_length(&paired, None), None);

        // fragment_base: fragment spans [0, 12); offsets are from its leftmost base.
        assert_eq!(
            fragment_base(&paired, Some(mate_end), 7),
            Some(FragmentBase { offset: 7, len: 12 })
        );
        assert_eq!(fragment_base(&paired, Some(mate_end), 12), None);
        assert_eq!(fragment_base(&paired, None, 7), None);

        // record_read_num: flag 0x40 = first in template.
        let r1 = Record::from_sam(
            &header_view,
            b"r\t67\tchr1\t1\t60\t5M\t=\t6\t10\tACGTA\tIIIII",
        )
        .unwrap();
        assert_eq!(record_read_num(&r1), 1);

        // read_is_first_in_reference: unpaired returns true.
        assert_eq!(read_is_first_in_reference(&unpaired), ReferenceOrder::First);
    }

    #[test]
    fn test_compare_record_to_reference_counts_mismatches() {
        let mut header = Header::new();
        let mut sq = HeaderRecord::new(b"SQ");
        sq.push_tag(b"SN", "chr1");
        sq.push_tag(b"LN", 100);
        header.push_record(&sq);
        let header_view = HeaderView::from_header(&header);

        // 4M: bases ACGT vs ref ACCT → position 2 is G vs C (mismatch).
        let record =
            Record::from_sam(&header_view, b"r1\t0\tchr1\t1\t60\t4M\t*\t0\t0\tACGT\tIIII").unwrap();

        let mut reference = HashMap::new();
        reference.insert("chr1".to_string(), b"ACCTACGT".to_vec());
        let mut tid_to_name = HashMap::new();
        tid_to_name.insert(0i32, "chr1".to_string());

        let context = ProcessingContext {
            reference: &reference,
            tid_to_name: &tid_to_name,
            bed_intervals: &[],
        };
        let config = ProcessingConfig {
            softclip_threshold: 0.0,
            min_base_quality: 0,
            is_methylation: false,
            mode_len: 4,
            min_map_quality: 0,
            required_flags: 0,
            filter_flags: 0,
            excl_flags: 0,
            use_insert_mode: false,
            position_mode: PositionMode::Read,
            overlap_mode: OverlapMode::Cut,
            min_fragment_length: 0,
            max_fragment_length: usize::MAX,
            min_read_position: 0,
            max_read_position: usize::MAX,
        };

        let mut counts: HashMap<InsertKey, usize> = HashMap::new();
        compare_record_to_reference(&record, &context, config, None, &mut counts);

        let total: usize = counts.values().sum();
        assert!(total > 0);

        // There should be a C>G (or strand-equivalent) mismatch key.
        let has_mismatch = counts
            .keys()
            .any(|k| k.base_change.contains('>') && k.base_change[0..1] != k.base_change[2..3]);
        assert!(has_mismatch);
    }

    #[test]
    fn test_compare_record_to_reference_restricts_to_position_range() {
        let mut header = Header::new();
        let mut sq = HeaderRecord::new(b"SQ");
        sq.push_tag(b"SN", "chr1");
        sq.push_tag(b"LN", 100);
        header.push_record(&sq);
        let header_view = HeaderView::from_header(&header);

        // 10M, forward strand: read-mode base_position equals read_pos + 1 here.
        let record = Record::from_sam(
            &header_view,
            b"r1\t0\tchr1\t1\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII",
        )
        .unwrap();

        let mut reference = HashMap::new();
        reference.insert("chr1".to_string(), b"ACGTACGTAC".to_vec());
        let mut tid_to_name = HashMap::new();
        tid_to_name.insert(0i32, "chr1".to_string());

        let context = ProcessingContext {
            reference: &reference,
            tid_to_name: &tid_to_name,
            bed_intervals: &[],
        };
        let mut config = ProcessingConfig {
            softclip_threshold: 0.0,
            min_base_quality: 0,
            is_methylation: false,
            mode_len: 10,
            min_map_quality: 0,
            required_flags: 0,
            filter_flags: 0,
            excl_flags: 0,
            use_insert_mode: false,
            position_mode: PositionMode::Read,
            overlap_mode: OverlapMode::Cut,
            min_fragment_length: 0,
            max_fragment_length: usize::MAX,
            min_read_position: 0,
            max_read_position: usize::MAX,
        };

        let mut unrestricted: HashMap<InsertKey, usize> = HashMap::new();
        compare_record_to_reference(&record, &context, config, None, &mut unrestricted);
        assert_eq!(unrestricted.values().sum::<usize>(), 10);

        // Restrict to positions 3-7 (1-based, inclusive): 5 of the 10 bases.
        config.min_read_position = 3;
        config.max_read_position = 7;
        let mut restricted: HashMap<InsertKey, usize> = HashMap::new();
        compare_record_to_reference(&record, &context, config, None, &mut restricted);
        assert_eq!(restricted.values().sum::<usize>(), 5);
        assert!(
            restricted
                .keys()
                .all(|k| k.base_position >= 3 && k.base_position <= 7)
        );
    }

    #[test]
    fn test_should_skip_record_branches() {
        let mut header = Header::new();
        let mut sq = HeaderRecord::new(b"SQ");
        sq.push_tag(b"SN", "chr1");
        sq.push_tag(b"LN", 100);
        header.push_record(&sq);
        let header_view = HeaderView::from_header(&header);

        let make_record = |flags: u16| {
            Record::from_sam(
                &header_view,
                &format!("r\t{flags}\tchr1\t1\t60\t4M\t*\t0\t0\tACGT\tIIII").into_bytes(),
            )
            .unwrap()
        };

        let base_config = ProcessingConfig {
            softclip_threshold: 0.0,
            min_base_quality: 0,
            is_methylation: false,
            mode_len: 4,
            min_map_quality: 0,
            required_flags: 0,
            filter_flags: 0,
            excl_flags: 0,
            use_insert_mode: false,
            position_mode: PositionMode::Read,
            overlap_mode: OverlapMode::Cut,
            min_fragment_length: 0,
            max_fragment_length: usize::MAX,
            min_read_position: 0,
            max_read_position: usize::MAX,
        };

        // No filters → not skipped.
        assert!(!should_skip_record(&make_record(0), base_config));

        // required_flags = 0x1 (paired), record flag = 0 → skipped.
        let mut cfg = base_config;
        cfg.required_flags = 0x1;
        assert!(should_skip_record(&make_record(0), cfg));

        // required_flags satisfied (flag includes 0x1) → not skipped.
        assert!(!should_skip_record(&make_record(0x1), cfg));

        // filter_flags = 0x4 (unmapped). Flag 0x4 set → skipped (is_unmapped() also true).
        let mut cfg2 = base_config;
        cfg2.filter_flags = 0x4;
        assert!(should_skip_record(&make_record(0x4), cfg2));

        // excl_flags: skipped if all bits match.
        let mut cfg3 = base_config;
        cfg3.excl_flags = 0x3;
        assert!(should_skip_record(&make_record(0x3), cfg3));
        assert!(!should_skip_record(&make_record(0x1), cfg3));
    }

    #[test]
    fn test_should_skip_whole_read_for_bed_cursor_advances() {
        let mut header = Header::new();
        let mut sq = HeaderRecord::new(b"SQ");
        sq.push_tag(b"SN", "chr1");
        sq.push_tag(b"LN", 1000);
        header.push_record(&sq);
        let header_view = HeaderView::from_header(&header);

        // Record at position 50-58 (8M).
        let record = Record::from_sam(
            &header_view,
            b"r\t0\tchr1\t51\t60\t8M\t*\t0\t0\tACGTACGT\tIIIIIIII",
        )
        .unwrap();

        // BED interval that covers 45-65 → read should be skipped.
        let intervals = vec![
            BedInterval { start: 10, end: 20 },
            BedInterval { start: 45, end: 65 },
        ];
        let mut cursor = 0usize;
        assert!(should_skip_whole_read_for_bed(
            &record,
            true,
            false,
            &intervals,
            &mut cursor
        ));
        // Cursor should have advanced past the first interval.
        assert!(cursor >= 1);
    }

    #[test]
    fn test_should_skip_whole_read_for_bed_half_open_boundaries() {
        let mut header = Header::new();
        let mut sq = HeaderRecord::new(b"SQ");
        sq.push_tag(b"SN", "chr1");
        sq.push_tag(b"LN", 1000);
        header.push_record(&sq);
        let header_view = HeaderView::from_header(&header);

        // SAM POS 51 with 8M covers 0-based [50, 58).
        let record = Record::from_sam(
            &header_view,
            b"r\t0\tchr1\t51\t60\t8M\t*\t0\t0\tACGTACGT\tIIIIIIII",
        )
        .unwrap();

        let overlaps = |start: i64, end: i64| {
            let mut cursor = 0usize;
            // Exclude mode skips exactly the reads that overlap.
            should_skip_whole_read_for_bed(
                &record,
                true,
                false,
                &[BedInterval { start, end }],
                &mut cursor,
            )
        };

        assert!(
            !overlaps(40, 50),
            "interval ending at read start only abuts"
        );
        assert!(
            !overlaps(58, 70),
            "interval starting at read end only abuts"
        );
        assert!(overlaps(40, 51), "shares the read's first base");
        assert!(overlaps(57, 70), "shares the read's last base");
        assert!(overlaps(53, 54), "single base inside the read");
    }

    #[test]
    fn test_should_skip_whole_read_for_bed_cursor_across_intervals() {
        let mut header = Header::new();
        let mut sq = HeaderRecord::new(b"SQ");
        sq.push_tag(b"SN", "chr1");
        sq.push_tag(b"LN", 1000);
        header.push_record(&sq);
        let header_view = HeaderView::from_header(&header);

        let intervals = vec![
            BedInterval { start: 10, end: 20 },
            BedInterval { start: 30, end: 40 },
            BedInterval { start: 60, end: 70 },
        ];

        // (0-based start, aligned length, overlaps any interval), in coordinate order as the
        // chunk loop sees them, so one cursor is carried across every read.
        let reads: [(i64, usize, bool); 10] = [
            (2, 8, false),  // [2,10) abuts the first interval's start
            (12, 8, true),  // [12,20) inside the first interval
            (15, 30, true), // [15,45) spans the first and second intervals
            (20, 8, false), // [20,28) starts at the first interval's end, in the gap
            (25, 8, true),  // [25,33) shares the second interval's first bases
            (38, 8, true),  // [38,46) shares the second interval's last bases
            (40, 8, false), // [40,48) starts at the second interval's end
            (52, 8, false), // [52,60) ends at the third interval's start
            (65, 8, true),  // [65,73) overlaps the third interval
            (80, 8, false), // [80,88) past every interval
        ];

        for include_only in [false, true] {
            let mut cursor = 0usize;
            for &(start, len, overlaps) in &reads {
                let sam = format!(
                    "r{start}\t0\tchr1\t{}\t60\t{len}M\t*\t0\t0\t{}\t{}",
                    start + 1,
                    "A".repeat(len),
                    "I".repeat(len)
                );
                let record = Record::from_sam(&header_view, sam.as_bytes()).unwrap();
                let skipped = should_skip_whole_read_for_bed(
                    &record,
                    true,
                    include_only,
                    &intervals,
                    &mut cursor,
                );
                // Exclude mode skips overlapping reads; include mode skips the rest.
                assert_eq!(
                    skipped,
                    overlaps != include_only,
                    "read at {start} (len {len}), include_only={include_only}"
                );
            }
            assert_eq!(cursor, intervals.len(), "cursor should pass every interval");
        }
    }

    #[test]
    fn test_should_skip_whole_read_for_bed_include_only() {
        let mut header = Header::new();
        let mut sq = HeaderRecord::new(b"SQ");
        sq.push_tag(b"SN", "chr1");
        sq.push_tag(b"LN", 1000);
        header.push_record(&sq);
        let header_view = HeaderView::from_header(&header);

        // Record at position 50-58 (8M).
        let record = Record::from_sam(
            &header_view,
            b"r\t0\tchr1\t51\t60\t8M\t*\t0\t0\tACGTACGT\tIIIIIIII",
        )
        .unwrap();

        // Overlapping interval: include-only keeps it (opposite of exclude mode).
        let overlapping = vec![BedInterval { start: 45, end: 65 }];
        let mut cursor = 0usize;
        assert!(!should_skip_whole_read_for_bed(
            &record,
            true,
            true,
            &overlapping,
            &mut cursor
        ));

        // Non-overlapping interval: include-only skips it.
        let non_overlapping = vec![BedInterval {
            start: 100,
            end: 200,
        }];
        let mut cursor = 0usize;
        assert!(should_skip_whole_read_for_bed(
            &record,
            true,
            true,
            &non_overlapping,
            &mut cursor
        ));

        // No intervals in this chunk at all: include-only skips everything.
        let mut cursor = 0usize;
        assert!(should_skip_whole_read_for_bed(
            &record,
            true,
            true,
            &[],
            &mut cursor
        ));
    }

    #[test]
    fn test_process_record_with_bed_mask_and_depth() {
        let mut header = Header::new();
        let mut sq = HeaderRecord::new(b"SQ");
        sq.push_tag(b"SN", "chr1");
        sq.push_tag(b"LN", 100);
        header.push_record(&sq);
        let header_view = HeaderView::from_header(&header);

        // 4M: positions 0-3.
        let record =
            Record::from_sam(&header_view, b"r\t0\tchr1\t1\t60\t4M\t*\t0\t0\tACGT\tIIII").unwrap();

        let mut reference = HashMap::new();
        reference.insert("chr1".to_string(), b"ACGTACGT".to_vec());
        let mut tid_to_name = HashMap::new();
        tid_to_name.insert(0i32, "chr1".to_string());

        // Mask positions 2 and 3 (0-based).
        let bed_intervals = vec![BedInterval { start: 2, end: 4 }];

        let context = ProcessingContext {
            reference: &reference,
            tid_to_name: &tid_to_name,
            bed_intervals: &bed_intervals,
        };
        let config = ProcessingConfig {
            softclip_threshold: 0.0,
            min_base_quality: 0,
            is_methylation: false,
            mode_len: 4,
            min_map_quality: 0,
            required_flags: 0,
            filter_flags: 0,
            excl_flags: 0,
            use_insert_mode: false,
            position_mode: PositionMode::Read,
            overlap_mode: OverlapMode::Cut,
            min_fragment_length: 0,
            max_fragment_length: usize::MAX,
            min_read_position: 0,
            max_read_position: usize::MAX,
        };

        let mut local_counts: HashMap<MismatchKey, usize> = HashMap::new();
        let mut genomic_counts: HashMap<GenomicMismatchKey, GenomicMismatchValue> = HashMap::new();
        let mut depth: HashMap<i64, usize> = HashMap::new();

        process_record(
            &record,
            &mut local_counts,
            Some(&mut genomic_counts),
            &context,
            &config,
            Some(&mut depth),
        );

        // Only positions 0 and 1 should be in depth (2 and 3 masked).
        assert_eq!(depth.len(), 2);
        assert!(depth.contains_key(&0));
        assert!(depth.contains_key(&1));
        assert!(!depth.contains_key(&2));

        // Total count entries should be 2 (one per unmasked position).
        let total: usize = local_counts.values().sum();
        assert_eq!(total, 2);
    }

    #[test]
    fn test_process_paired_reads_with_overlap_updates_overlap_and_inconsistency() {
        let mut header = Header::new();
        let mut sq = HeaderRecord::new(b"SQ");
        sq.push_tag(b"SN", "chr1");
        sq.push_tag(b"LN", 200);
        header.push_record(&sq);
        let header_view = HeaderView::from_header(&header);

        // read1: pos 1-8 (0-based 0-7), read2: pos 5-12 (0-based 4-11). Overlap 4-7.
        let read1 = Record::from_sam(
            &header_view,
            b"r\t99\tchr1\t1\t60\t8M\t=\t5\t12\tACGTACGT\tIIIIIIII\tMC:Z:8M",
        )
        .unwrap();
        let read2 = Record::from_sam(
            &header_view,
            b"r\t147\tchr1\t5\t60\t8M\t=\t1\t-12\tACGTACGT\tIIIIIIII\tMC:Z:8M",
        )
        .unwrap();

        let mut reference = HashMap::new();
        reference.insert("chr1".to_string(), b"ACGTACGTACGTACGTACGT".to_vec());
        let mut tid_to_name = HashMap::new();
        tid_to_name.insert(0i32, "chr1".to_string());

        let context = ProcessingContext {
            reference: &reference,
            tid_to_name: &tid_to_name,
            bed_intervals: &[],
        };
        let config = ProcessingConfig {
            softclip_threshold: 0.0,
            min_base_quality: 0,
            is_methylation: false,
            mode_len: 8,
            min_map_quality: 0,
            required_flags: 0,
            filter_flags: 0,
            excl_flags: 0,
            use_insert_mode: false,
            position_mode: PositionMode::Read,
            overlap_mode: OverlapMode::Cut,
            min_fragment_length: 0,
            max_fragment_length: usize::MAX,
            min_read_position: 0,
            max_read_position: usize::MAX,
        };

        let mut local_counts: HashMap<MismatchKey, usize> = HashMap::new();
        let mut overlap_counts: HashMap<MismatchKey, usize> = HashMap::new();
        let mut inconsistency_counts: HashMap<InconsistencyKey, usize> = HashMap::new();
        let mut genomic_counts: HashMap<GenomicMismatchKey, GenomicMismatchValue> = HashMap::new();
        let mut depth: HashMap<i64, usize> = HashMap::new();

        let mut counts = OverlapCounts {
            local_counts: &mut local_counts,
            overlap_counts: &mut overlap_counts,
            inconsistency_counts: &mut inconsistency_counts,
            opportunity_counts: None,
            genomic_counts: Some(&mut genomic_counts),
            genomic_depth: Some(&mut depth),
        };

        process_paired_reads_with_overlap(&read1, &read2, (4, 8), &mut counts, &context, config);

        // Overlap positions (4-7) are counted in overlap_counts.
        let overlap_total: usize = overlap_counts.values().sum();
        assert!(overlap_total > 0);
        // Non-overlap positions counted in local_counts.
        let local_total: usize = local_counts.values().sum();
        assert!(local_total > 0);
        // Depth map should have entries.
        assert!(!depth.is_empty());
    }

    /// Runs `process_paired_reads_with_overlap` on reads over ref ACGTACGTACGT... with the
    /// overlap at 0-based 4..8; returns the genomic counts and depth.
    fn paired_genomic_counts(
        read1_sam: &[u8],
        read2_sam: &[u8],
        min_map_quality: u8,
        min_base_quality: u8,
    ) -> (
        HashMap<GenomicMismatchKey, GenomicMismatchValue>,
        HashMap<i64, usize>,
    ) {
        let mut header = Header::new();
        let mut sq = HeaderRecord::new(b"SQ");
        sq.push_tag(b"SN", "chr1");
        sq.push_tag(b"LN", 200);
        header.push_record(&sq);
        let header_view = HeaderView::from_header(&header);
        let read1 = Record::from_sam(&header_view, read1_sam).unwrap();
        let read2 = Record::from_sam(&header_view, read2_sam).unwrap();

        let mut reference = HashMap::new();
        reference.insert("chr1".to_string(), b"ACGTACGTACGTACGTACGT".to_vec());
        let mut tid_to_name = HashMap::new();
        tid_to_name.insert(0i32, "chr1".to_string());
        let context = ProcessingContext {
            reference: &reference,
            tid_to_name: &tid_to_name,
            bed_intervals: &[],
        };
        let config = ProcessingConfig {
            softclip_threshold: 0.0,
            min_base_quality,
            is_methylation: false,
            mode_len: 8,
            min_map_quality,
            required_flags: 0,
            filter_flags: 0,
            excl_flags: 0,
            use_insert_mode: false,
            position_mode: PositionMode::Read,
            overlap_mode: OverlapMode::Cut,
            min_fragment_length: 0,
            max_fragment_length: usize::MAX,
            min_read_position: 0,
            max_read_position: usize::MAX,
        };

        let mut local_counts: HashMap<MismatchKey, usize> = HashMap::new();
        let mut overlap_counts: HashMap<MismatchKey, usize> = HashMap::new();
        let mut inconsistency_counts: HashMap<InconsistencyKey, usize> = HashMap::new();
        let mut genomic_counts: HashMap<GenomicMismatchKey, GenomicMismatchValue> = HashMap::new();
        let mut depth: HashMap<i64, usize> = HashMap::new();
        let mut counts = OverlapCounts {
            local_counts: &mut local_counts,
            overlap_counts: &mut overlap_counts,
            inconsistency_counts: &mut inconsistency_counts,
            opportunity_counts: None,
            genomic_counts: Some(&mut genomic_counts),
            genomic_depth: Some(&mut depth),
        };
        process_paired_reads_with_overlap(&read1, &read2, (4, 8), &mut counts, &context, config);
        (genomic_counts, depth)
    }

    #[test]
    fn test_paired_reads_record_read2_mismatch_outside_overlap() {
        // read2 (0-based 4..12) carries T over the reference G at 10, past the overlap.
        let (genomic, depth) = paired_genomic_counts(
            b"r\t99\tchr1\t1\t60\t8M\t=\t5\t12\tACGTACGT\tIIIIIIII\tMC:Z:8M",
            b"r\t147\tchr1\t5\t60\t8M\t=\t1\t-12\tACGTACTT\tIIIIIIII\tMC:Z:8M",
            0,
            0,
        );
        let key = GenomicMismatchKey {
            chromosome: "chr1".to_string(),
            mismatch_type: "G>T".to_string(),
            genomic_position: 10,
        };
        assert_eq!(
            genomic.get(&key).map(|v| v.supporting_reads),
            Some(1),
            "{genomic:?}"
        );
        assert_eq!(
            genomic.get(&key).map(|v| v.distinct_read_positions()),
            Some(1)
        );
        assert_eq!(depth.get(&10), Some(&1));
        // Overlap (4..8): one fragment, one observation -- same unit as the mismatch count.
        assert_eq!(depth.get(&5), Some(&1));
    }

    #[test]
    fn test_paired_reads_depth_skips_bases_below_min_base_quality() {
        // read1 (0-based 0..8) has Q2 ('#') at 2 (outside the overlap) and at 5 (inside
        // it, where read1 is the counted mate); everything else is Q40 ('I').
        let (_genomic, depth) = paired_genomic_counts(
            b"r\t99\tchr1\t1\t60\t8M\t=\t5\t12\tACGTACGT\tII#II#II\tMC:Z:8M",
            b"r\t147\tchr1\t5\t60\t8M\t=\t1\t-12\tACGTACGT\tIIIIIIII\tMC:Z:8M",
            0,
            20,
        );
        // A base dropped from the mismatch count must not count toward depth either.
        assert_eq!(depth.get(&2), None, "{depth:?}");
        assert_eq!(depth.get(&5), None, "{depth:?}");
        assert_eq!(depth.get(&1), Some(&1));
        assert_eq!(depth.get(&4), Some(&1));
        assert_eq!(depth.get(&10), Some(&1));
    }

    #[test]
    fn test_paired_reads_count_overlap_from_read2_when_read1_is_filtered() {
        // read1 fails MAPQ; read2 carries A over the reference C at 5, inside the overlap.
        let (genomic, depth) = paired_genomic_counts(
            b"r\t99\tchr1\t1\t0\t8M\t=\t5\t12\tACGTACGT\tIIIIIIII\tMC:Z:8M",
            b"r\t147\tchr1\t5\t60\t8M\t=\t1\t-12\tAAGTACGT\tIIIIIIII\tMC:Z:8M",
            10,
            0,
        );
        let key = GenomicMismatchKey {
            chromosome: "chr1".to_string(),
            mismatch_type: "C>A".to_string(),
            genomic_position: 5,
        };
        assert_eq!(
            genomic.get(&key).map(|v| v.supporting_reads),
            Some(1),
            "{genomic:?}"
        );
        assert_eq!(
            genomic.get(&key).map(|v| v.distinct_read_positions()),
            Some(1)
        );
        assert_eq!(depth.get(&5), Some(&1));
        assert_eq!(depth.get(&0), None, "filtered read1 must add no depth");
    }

    #[test]
    fn test_process_paired_reads_with_overlap_counts_opportunities() {
        let mut header = Header::new();
        let mut sq = HeaderRecord::new(b"SQ");
        sq.push_tag(b"SN", "chr1");
        sq.push_tag(b"LN", 200);
        header.push_record(&sq);
        let header_view = HeaderView::from_header(&header);

        // Overlap is ref 4..8: read1 (forward) stored 4..7 vs read2 (reverse) stored 0..3.
        // On the read axis (mode_len 8, from each read's 5' end) that is R1 5..8 vs R2 8..5.
        // read2 quals: Q20, Q40, Q10 (below -q 20, not compared), Q30; read2 stored 3 is A vs T.
        let read1 = Record::from_sam(
            &header_view,
            b"r\t99\tchr1\t1\t60\t8M\t=\t5\t12\tACGTACGT\tIIIIIIII\tMC:Z:8M",
        )
        .unwrap();
        let read2 = Record::from_sam(
            &header_view,
            b"r\t147\tchr1\t5\t60\t8M\t=\t1\t-12\tACGAACGT\t5I+?IIII\tMC:Z:8M",
        )
        .unwrap();

        let mut reference = HashMap::new();
        reference.insert("chr1".to_string(), b"ACGTACGTACGTACGTACGT".to_vec());
        let mut tid_to_name = HashMap::new();
        tid_to_name.insert(0i32, "chr1".to_string());
        let context = ProcessingContext {
            reference: &reference,
            tid_to_name: &tid_to_name,
            bed_intervals: &[],
        };
        let config = ProcessingConfig {
            softclip_threshold: 0.0,
            min_base_quality: 20,
            is_methylation: false,
            mode_len: 8,
            min_map_quality: 0,
            required_flags: 0,
            filter_flags: 0,
            excl_flags: 0,
            use_insert_mode: false,
            position_mode: PositionMode::Read,
            overlap_mode: OverlapMode::Cut,
            min_fragment_length: 0,
            max_fragment_length: usize::MAX,
            min_read_position: 0,
            max_read_position: usize::MAX,
        };

        let mut local_counts: HashMap<MismatchKey, usize> = HashMap::new();
        let mut overlap_counts: HashMap<MismatchKey, usize> = HashMap::new();
        let mut inconsistency_counts: HashMap<InconsistencyKey, usize> = HashMap::new();
        let mut opportunity_counts: HashMap<OverlapOpportunityKey, OverlapOpportunityCounts> =
            HashMap::new();
        let mut counts = OverlapCounts {
            local_counts: &mut local_counts,
            overlap_counts: &mut overlap_counts,
            inconsistency_counts: &mut inconsistency_counts,
            opportunity_counts: Some(&mut opportunity_counts),
            genomic_counts: None,
            genomic_depth: None,
        };

        process_paired_reads_with_overlap(&read1, &read2, (4, 8), &mut counts, &context, config);

        let key = |r1, r2, base, bin| OverlapOpportunityKey {
            read1_position: r1,
            read2_position: r2,
            read1_base: base,
            min_quality_bin: bin,
        };
        let expected: HashMap<_, _> = [
            (key(5, 8, 'A', 20), (1, 0)),
            (key(6, 7, 'C', 40), (1, 0)),
            (key(8, 5, 'T', 30), (1, 1)),
        ]
        .into_iter()
        .map(|(k, (compared, discordant))| {
            (
                k,
                OverlapOpportunityCounts {
                    compared,
                    discordant,
                },
            )
        })
        .collect();
        assert_eq!(opportunity_counts, expected);

        // Every discordant opportunity appears in the inconsistency table and vice versa.
        let discordant_total: usize = opportunity_counts.values().map(|v| v.discordant).sum();
        assert_eq!(
            inconsistency_counts.values().sum::<usize>(),
            discordant_total
        );
        assert_eq!(
            inconsistency_counts.get(&InconsistencyKey {
                discordance_type: "R1:T_R2:A".to_string(),
                read1_position: 8,
                read2_position: 5,
            }),
            Some(&1)
        );

        let mut buf = Vec::new();
        write_overlap_opportunities_to_writer(&opportunity_counts, &mut buf).unwrap();
        assert_eq!(
            String::from_utf8(buf).unwrap(),
            "r1_position\tr2_position\tr1_base\tmin_quality_bin\tcompared\tdiscordant\n\
             5\t8\tA\t20\t1\t0\n\
             6\t7\tC\t40\t1\t0\n\
             8\t5\tT\t30\t1\t1\n"
        );
    }

    #[test]
    fn test_overlap_comparisons_label_mates_by_flag_not_bam_order() {
        let mut header = Header::new();
        let mut sq = HeaderRecord::new(b"SQ");
        sq.push_tag(b"SN", "chr1");
        sq.push_tag(b"LN", 200);
        header.push_record(&sq);
        let header_view = HeaderView::from_header(&header);

        // Leftmost mate is read 2 (163: forward); rightmost is read 1 (83: reverse).
        // Overlap ref 4..8. At ref 7 read 2 has G and read 1 has T (stored, forward strand).
        let left_r2 = Record::from_sam(
            &header_view,
            b"r\t163\tchr1\t1\t60\t8M\t=\t5\t12\tACGTACGG\tIIIIIIII\tMC:Z:8M",
        )
        .unwrap();
        let right_r1 = Record::from_sam(
            &header_view,
            b"r\t83\tchr1\t5\t60\t8M\t=\t1\t-12\tACGTACGT\tIIIIIIII\tMC:Z:8M",
        )
        .unwrap();

        let mut reference = HashMap::new();
        reference.insert("chr1".to_string(), b"ACGTACGTACGTACGTACGT".to_vec());
        let mut tid_to_name = HashMap::new();
        tid_to_name.insert(0i32, "chr1".to_string());
        let context = ProcessingContext {
            reference: &reference,
            tid_to_name: &tid_to_name,
            bed_intervals: &[],
        };
        let config = ProcessingConfig {
            softclip_threshold: 0.0,
            min_base_quality: 20,
            is_methylation: false,
            mode_len: 8,
            min_map_quality: 0,
            required_flags: 0,
            filter_flags: 0,
            excl_flags: 0,
            use_insert_mode: false,
            position_mode: PositionMode::Read,
            overlap_mode: OverlapMode::Cut,
            min_fragment_length: 0,
            max_fragment_length: usize::MAX,
            min_read_position: 0,
            max_read_position: usize::MAX,
        };

        let mut local_counts: HashMap<MismatchKey, usize> = HashMap::new();
        let mut overlap_counts: HashMap<MismatchKey, usize> = HashMap::new();
        let mut inconsistency_counts: HashMap<InconsistencyKey, usize> = HashMap::new();
        let mut opportunity_counts: HashMap<OverlapOpportunityKey, OverlapOpportunityCounts> =
            HashMap::new();
        let mut counts = OverlapCounts {
            local_counts: &mut local_counts,
            overlap_counts: &mut overlap_counts,
            inconsistency_counts: &mut inconsistency_counts,
            opportunity_counts: Some(&mut opportunity_counts),
            genomic_counts: None,
            genomic_depth: None,
        };

        // BAM order: leftmost (read 2) first, as tasmanian-diagnostics passes them.
        process_paired_reads_with_overlap(
            &left_r2,
            &right_r1,
            (4, 8),
            &mut counts,
            &context,
            config,
        );

        // Read 1 is reverse: its stored index 3 (ref 7) is 5th from its 5' end; read 2's
        // stored index 7 is 8th from its 5' end. Bases are complemented into read 1's
        // orientation: T/G on the forward strand reads as A/C.
        let expected_inconsistencies: HashMap<InconsistencyKey, usize> = [(
            InconsistencyKey {
                discordance_type: "R1:A_R2:C".to_string(),
                read1_position: 5,
                read2_position: 8,
            },
            1,
        )]
        .into_iter()
        .collect();
        assert_eq!(inconsistency_counts, expected_inconsistencies);

        let key = |r1, r2, base| OverlapOpportunityKey {
            read1_position: r1,
            read2_position: r2,
            read1_base: base,
            min_quality_bin: 40,
        };
        let expected: HashMap<_, _> = [
            (key(8, 5, 'T'), (1, 0)),
            (key(7, 6, 'G'), (1, 0)),
            (key(6, 7, 'C'), (1, 0)),
            (key(5, 8, 'A'), (1, 1)),
        ]
        .into_iter()
        .map(|(k, (compared, discordant))| {
            (
                k,
                OverlapOpportunityCounts {
                    compared,
                    discordant,
                },
            )
        })
        .collect();
        assert_eq!(opportunity_counts, expected);
    }

    #[test]
    fn test_optical_duplicates_compared_with_original_by_cycle() {
        let mut header = Header::new();
        let mut sq = HeaderRecord::new(b"SQ");
        sq.push_tag(b"SN", "chr1");
        sq.push_tag(b"LN", 400);
        header.push_record(&sq);
        let hv = HeaderView::from_header(&header);
        let rec = |line: &str| Record::from_sam(&hv, line.as_bytes()).unwrap();
        let q = "I".repeat(20);

        let reference = "ACGT".repeat(100);
        let r1_seq = &reference[10..30]; // forward, 5' at ref 10
        let r2_seq = &reference[50..70]; // reverse, 5' at ref 69
        // R1 duplicate: cycle 2 A->C, and soft-clipped 2 bp at its 5' end (same unclipped start).
        let mut r1_dup = r1_seq.as_bytes().to_vec();
        r1_dup[2] = b'C';
        let r1_dup = String::from_utf8(r1_dup).unwrap();
        // R2 duplicate: stored index 19 (its cycle 0) C->A.
        let mut r2_dup = r2_seq.as_bytes().to_vec();
        r2_dup[19] = b'A';
        let r2_dup = String::from_utf8(r2_dup).unwrap();

        let records = vec![
            // Set A: original pair and its optical duplicate pair -> compared.
            rec(&format!(
                "o\t99\tchr1\t11\t60\t20M\t=\t51\t60\t{r1_seq}\t{q}\tMC:Z:20M"
            )),
            rec(&format!(
                "o\t147\tchr1\t51\t60\t20M\t=\t11\t-60\t{r2_seq}\t{q}\tMC:Z:20M"
            )),
            rec(&format!(
                "d\t1123\tchr1\t13\t60\t2S18M\t=\t51\t58\t{r1_dup}\t{q}\tMC:Z:20M\tdt:Z:SQ"
            )),
            rec(&format!(
                "d\t1171\tchr1\t51\t60\t20M\t=\t13\t-58\t{r2_dup}\t{q}\tMC:Z:2S18M\tdt:Z:SQ"
            )),
            // Set B: optical and library duplicate of one original -> skipped as mixed.
            rec(&format!(
                "b\t99\tchr1\t101\t60\t20M\t=\t151\t70\t{r1_seq}\t{q}\tMC:Z:20M"
            )),
            rec(&format!(
                "bs\t1123\tchr1\t101\t60\t20M\t=\t151\t70\t{r1_seq}\t{q}\tMC:Z:20M\tDT:Z:SQ"
            )),
            rec(&format!(
                "bl\t1123\tchr1\t101\t60\t20M\t=\t151\t70\t{r1_seq}\t{q}\tMC:Z:20M\tDT:Z:LB"
            )),
            // Set C: optical duplicate whose original is absent -> skipped.
            rec(&format!(
                "c\t1123\tchr1\t201\t60\t20M\t=\t251\t70\t{r1_seq}\t{q}\tMC:Z:20M\tdt:Z:SQ"
            )),
        ];
        assert_eq!(duplicate_kind(&records[0]), DuplicateKind::NotDuplicate);
        assert_eq!(duplicate_kind(&records[2]), DuplicateKind::Optical);
        assert_eq!(duplicate_kind(&records[6]), DuplicateKind::Library);
        assert_eq!(
            duplicate_set_key(&records[0]),
            duplicate_set_key(&records[2])
        );
        assert_eq!(
            duplicate_set_key(&records[1]),
            duplicate_set_key(&records[3])
        );

        let config = ProcessingConfig {
            softclip_threshold: 0.0,
            min_base_quality: 20,
            is_methylation: false,
            mode_len: 20,
            min_map_quality: 0,
            required_flags: 0,
            filter_flags: 0,
            excl_flags: 0,
            use_insert_mode: false,
            position_mode: PositionMode::Read,
            overlap_mode: OverlapMode::Cut,
            min_fragment_length: 0,
            max_fragment_length: usize::MAX,
            min_read_position: 0,
            max_read_position: usize::MAX,
        };
        let mut counts: HashMap<OpticalDuplicateKey, usize> = HashMap::new();
        let mut stats = OpticalDuplicateStats::default();
        collect_optical_duplicate_comparisons(&records, &config, &mut counts, &mut stats);

        assert_eq!(
            stats,
            OpticalDuplicateStats {
                optical_reads: 4,
                sets_compared: 2,
                duplicates_compared: 2,
                sets_skipped_mixed: 1,
                sets_skipped_no_original: 1,
                sets_skipped_multiple_originals: 0,
            }
        );
        // Every cycle of both reads was compared once.
        assert_eq!(counts.values().sum::<usize>(), 40);
        // R1 cycle 2 is axis position 3. R2's cycle 0 is axis position 1, and its bases are
        // complemented into read orientation (stored C/A read as G/T).
        let discordant: HashMap<_, _> = counts
            .iter()
            .filter(|(k, _)| k.original_base != k.duplicate_base)
            .map(|(k, v)| (k.clone(), *v))
            .collect();
        let key = |read_num, position, original_base, duplicate_base| OpticalDuplicateKey {
            read_num,
            position,
            original_base,
            duplicate_base,
            min_quality_bin: 40,
        };
        assert_eq!(
            discordant,
            HashMap::from([(key(1, 3, 'A', 'C'), 1), (key(2, 1, 'G', 'T'), 1)])
        );

        let mut buf = Vec::new();
        write_optical_duplicates_to_writer(&counts, &mut buf).unwrap();
        let text = String::from_utf8(buf).unwrap();
        assert!(text.starts_with(
            "read_num\tposition\toriginal_base\tduplicate_base\tmin_quality_bin\tcount\n"
        ));
        assert!(text.contains("\n1\t3\tA\tC\t40\t1\n"));
    }

    #[test]
    fn test_softclip_qualification_and_side_bounds() {
        let mut header = Header::new();
        let mut sq = HeaderRecord::new(b"SQ");
        sq.push_tag(b"SN", "chr1");
        sq.push_tag(b"LN", 1000);
        header.push_record(&sq);
        let header_view = HeaderView::from_header(&header);

        let record = Record::from_sam(
            &header_view,
            b"read1\t0\tchr1\t3\t60\t2S6M2S\t*\t0\t0\tAACCCCGGGG\tIIIIIIIIII",
        )
        .unwrap();

        let ref_seq = b"AATTTTTTAA";
        let qualifying = qualifying_softclip_comparisons(&record, ref_seq, 0.66);

        // Left soft-clip (AA vs AA) qualifies; right soft-clip (GG vs AA) does not.
        assert_eq!(qualifying.len(), 2);
        assert_eq!(qualifying[0].read_pos, 0);
        assert_eq!(qualifying[0].ref_pos, 0);
        assert_eq!(qualifying[1].read_pos, 1);
        assert_eq!(qualifying[1].ref_pos, 1);

        // Out-of-bounds soft-clip extraction returns an empty comparison set.
        let out_of_bounds = softclip_side_comparisons(&record, ref_seq, 9, 4, 8);
        assert!(out_of_bounds.is_empty());
    }

    #[test]
    fn test_mate_end_overlap_and_fragment_helpers() {
        let mut header = Header::new();
        let mut sq = HeaderRecord::new(b"SQ");
        sq.push_tag(b"SN", "chr1");
        sq.push_tag(b"LN", 1000);
        header.push_record(&sq);
        let header_view = HeaderView::from_header(&header);

        let paired = Record::from_sam(
            &header_view,
            b"read1\t99\tchr1\t1\t60\t8M\t=\t5\t12\tACGTACGT\tIIIIIIII\tMC:Z:8M",
        )
        .unwrap();
        let no_mc = Record::from_sam(
            &header_view,
            b"read1\t99\tchr1\t1\t60\t8M\t=\t5\t12\tACGTACGT\tIIIIIIII",
        )
        .unwrap();
        let unpaired = Record::from_sam(
            &header_view,
            b"read1\t0\tchr1\t1\t60\t8M\t*\t0\t0\tACGTACGT\tIIIIIIII\tMC:Z:8M",
        )
        .unwrap();

        let mate_end = mc_mate_end(&paired).unwrap();
        assert_eq!(mate_end, 12);
        assert_eq!(overlap_interval(&paired, Some(mate_end)), Some((4, 8)));
        assert_eq!(estimated_fragment_length(&paired, Some(mate_end)), Some(12));

        assert_eq!(mc_mate_end(&no_mc), None);
        assert_eq!(mc_mate_end(&unpaired), None);
        assert_eq!(estimated_fragment_length(&paired, None), None);
    }

    #[test]
    fn test_process_record_skips_secondary_records() {
        let mut header = Header::new();
        let mut sq = HeaderRecord::new(b"SQ");
        sq.push_tag(b"SN", "chr1");
        sq.push_tag(b"LN", 1000);
        header.push_record(&sq);
        let header_view = HeaderView::from_header(&header);

        // Flag 256 = secondary alignment.
        let secondary = Record::from_sam(
            &header_view,
            b"read1\t256\tchr1\t1\t60\t4M\t*\t0\t0\tACGT\tIIII",
        )
        .unwrap();

        let mut reference = HashMap::new();
        reference.insert("chr1".to_string(), b"ACGTACGT".to_vec());
        let mut tid_to_name = HashMap::new();
        tid_to_name.insert(0i32, "chr1".to_string());

        let context = ProcessingContext {
            reference: &reference,
            tid_to_name: &tid_to_name,
            bed_intervals: &[],
        };
        let config = ProcessingConfig {
            softclip_threshold: 0.0,
            min_base_quality: 0,
            is_methylation: false,
            mode_len: 4,
            min_map_quality: 0,
            required_flags: 0,
            filter_flags: 0,
            excl_flags: 0,
            use_insert_mode: false,
            position_mode: PositionMode::Read,
            overlap_mode: OverlapMode::Cut,
            min_fragment_length: 0,
            max_fragment_length: usize::MAX,
            min_read_position: 0,
            max_read_position: usize::MAX,
        };

        let mut local_counts: HashMap<MismatchKey, usize> = HashMap::new();
        let mut genomic_counts: HashMap<GenomicMismatchKey, GenomicMismatchValue> = HashMap::new();
        let mut depth: HashMap<i64, usize> = HashMap::new();

        process_record(
            &secondary,
            &mut local_counts,
            Some(&mut genomic_counts),
            &context,
            &config,
            Some(&mut depth),
        );

        assert!(local_counts.is_empty());
        assert!(genomic_counts.is_empty());
        assert!(depth.is_empty());
    }

    #[test]
    fn test_compare_record_cut_vs_stretch_for_read2_overlap() {
        let mut header = Header::new();
        let mut sq = HeaderRecord::new(b"SQ");
        sq.push_tag(b"SN", "chr1");
        sq.push_tag(b"LN", 1000);
        header.push_record(&sq);
        let header_view = HeaderView::from_header(&header);

        // read2 (flag 0x93 = 0x80|0x10|0x2|0x1), positions 5-12 (0-based 4-11).
        // Mate is at pos 1-8. Overlap region [4, 8).
        let read2 = Record::from_sam(
            &header_view,
            b"r\t147\tchr1\t5\t60\t8M\t=\t1\t-12\tACGTACGT\tIIIIIIII\tMC:Z:8M",
        )
        .unwrap();

        let mut reference = HashMap::new();
        reference.insert("chr1".to_string(), b"ACGTACGTACGTACGTACGT".to_vec());
        let mut tid_to_name = HashMap::new();
        tid_to_name.insert(0i32, "chr1".to_string());

        let context = ProcessingContext {
            reference: &reference,
            tid_to_name: &tid_to_name,
            bed_intervals: &[],
        };

        let mate_end = mc_mate_end(&read2);

        // Cut mode: read2 skips overlap bases → fewer (or no overlap) counts.
        let config_cut = ProcessingConfig {
            softclip_threshold: 0.0,
            min_base_quality: 0,
            is_methylation: false,
            mode_len: 8,
            min_map_quality: 0,
            required_flags: 0,
            filter_flags: 0,
            excl_flags: 0,
            use_insert_mode: false,
            position_mode: PositionMode::Read,
            overlap_mode: OverlapMode::Cut,
            min_fragment_length: 0,
            max_fragment_length: usize::MAX,
            min_read_position: 0,
            max_read_position: usize::MAX,
        };

        let mut cut_counts: HashMap<InsertKey, usize> = HashMap::new();
        compare_record_to_reference(&read2, &context, config_cut, mate_end, &mut cut_counts);
        let cut_total: usize = cut_counts.values().sum();

        // Stretch mode: no bases are dropped.
        let config_stretch = ProcessingConfig {
            overlap_mode: OverlapMode::Stretch,
            ..config_cut
        };
        let mut stretch_counts: HashMap<InsertKey, usize> = HashMap::new();
        compare_record_to_reference(
            &read2,
            &context,
            config_stretch,
            mate_end,
            &mut stretch_counts,
        );
        let stretch_total: usize = stretch_counts.values().sum();

        // Stretch should have >= Cut (overlap bases not dropped).
        assert!(stretch_total >= cut_total);
    }

    #[test]
    fn test_compare_record_to_reference_methylation_collapse() {
        let mut header = Header::new();
        let mut sq = HeaderRecord::new(b"SQ");
        sq.push_tag(b"SN", "chr1");
        sq.push_tag(b"LN", 100);
        header.push_record(&sq);
        let header_view = HeaderView::from_header(&header);

        // Sequence: T at position 0 vs reference C at position 0.
        // With methylation=true: C>T should collapse to C>C.
        let record =
            Record::from_sam(&header_view, b"r1\t0\tchr1\t1\t60\t2M\t*\t0\t0\tTG\tII").unwrap();

        let mut reference = HashMap::new();
        reference.insert("chr1".to_string(), b"CGTACGT".to_vec());
        let mut tid_to_name = HashMap::new();
        tid_to_name.insert(0i32, "chr1".to_string());

        let context = ProcessingContext {
            reference: &reference,
            tid_to_name: &tid_to_name,
            bed_intervals: &[],
        };
        let config = ProcessingConfig {
            softclip_threshold: 0.0,
            min_base_quality: 0,
            is_methylation: true,
            mode_len: 2,
            min_map_quality: 0,
            required_flags: 0,
            filter_flags: 0,
            excl_flags: 0,
            use_insert_mode: false,
            position_mode: PositionMode::Read,
            overlap_mode: OverlapMode::Cut,
            min_fragment_length: 0,
            max_fragment_length: usize::MAX,
            min_read_position: 0,
            max_read_position: usize::MAX,
        };

        let mut counts: HashMap<InsertKey, usize> = HashMap::new();
        compare_record_to_reference(&record, &context, config, None, &mut counts);

        // The C>T should have been collapsed to C>C.
        let has_collapse = counts.keys().any(|k| k.base_change == "C>C");
        assert!(
            has_collapse,
            "Expected C>C key for methylation collapse, got: {:?}",
            counts
        );
    }

    #[test]
    fn test_should_skip_whole_read_for_bed_early_returns() {
        let mut header = Header::new();
        let mut sq = HeaderRecord::new(b"SQ");
        sq.push_tag(b"SN", "chr1");
        sq.push_tag(b"LN", 1000);
        header.push_record(&sq);
        let header_view = HeaderView::from_header(&header);

        let record = Record::from_sam(
            &header_view,
            b"read1\t0\tchr1\t21\t60\t8M\t*\t0\t0\tACGTACGT\tIIIIIIII",
        )
        .unwrap();

        let mut cursor = 0usize;
        // filter_whole_reads=false → always false.
        assert!(!should_skip_whole_read_for_bed(
            &record,
            false,
            false,
            &[],
            &mut cursor
        ));
        // empty BED, exclude mode → always false (nothing to exclude).
        assert!(!should_skip_whole_read_for_bed(
            &record,
            true,
            false,
            &[],
            &mut cursor
        ));
    }

    // ── count_softclip_mismatches (via process_record) ──────────────────────

    #[test]
    fn test_count_softclip_mismatches_via_process_record() {
        let mut header = Header::new();
        let mut sq = HeaderRecord::new(b"SQ");
        sq.push_tag(b"SN", "chr1");
        sq.push_tag(b"LN", 100);
        header.push_record(&sq);
        let header_view = HeaderView::from_header(&header);

        // pos=3 (1-based) → ref_pos=2 (0-based). Left clip 2 → genome 0,1 (AA).
        // 6M at ref 2-7 (CCCCGG). Right clip 2 → genome 8,9 (TT).
        let record = Record::from_sam(
            &header_view,
            b"read1\t0\tchr1\t3\t60\t2S6M2S\t*\t0\t0\tAACCCCGGTT\tIIIIIIIIII",
        )
        .unwrap();

        let mut reference = HashMap::new();
        reference.insert("chr1".to_string(), b"AACCCCGGTT".to_vec());
        let mut tid_to_name = HashMap::new();
        tid_to_name.insert(0i32, "chr1".to_string());

        let context = ProcessingContext {
            reference: &reference,
            tid_to_name: &tid_to_name,
            bed_intervals: &[],
        };
        let config = ProcessingConfig {
            softclip_threshold: 0.5,
            min_base_quality: 0,
            is_methylation: false,
            mode_len: 10,
            min_map_quality: 0,
            required_flags: 0,
            filter_flags: 0,
            excl_flags: 0,
            use_insert_mode: false,
            position_mode: PositionMode::Read,
            overlap_mode: OverlapMode::Cut,
            min_fragment_length: 0,
            max_fragment_length: usize::MAX,
            min_read_position: 0,
            max_read_position: usize::MAX,
        };

        let mut local_counts: HashMap<MismatchKey, usize> = HashMap::new();
        let mut genomic_counts: HashMap<GenomicMismatchKey, GenomicMismatchValue> = HashMap::new();
        let mut depth: HashMap<i64, usize> = HashMap::new();

        process_record(
            &record,
            &mut local_counts,
            Some(&mut genomic_counts),
            &context,
            &config,
            Some(&mut depth),
        );

        // All bases match → no cross-base substitutions.
        let has_substitution = local_counts
            .keys()
            .any(|k| k.mismatch_type.len() == 3 && k.mismatch_type[0..1] != k.mismatch_type[2..3]);
        assert!(
            !has_substitution,
            "unexpected substitution mismatches: {:?}",
            local_counts
        );

        // Right clip CC vs TT → 0% match → below threshold → not added.
        let record2 = Record::from_sam(
            &header_view,
            b"read2\t0\tchr1\t3\t60\t2S6M2S\t*\t0\t0\tAACCCCGGCC\tIIIIIIIIII",
        )
        .unwrap();

        let mut local2: HashMap<MismatchKey, usize> = HashMap::new();
        let mut genomic2: HashMap<GenomicMismatchKey, GenomicMismatchValue> = HashMap::new();
        let mut depth2: HashMap<i64, usize> = HashMap::new();

        process_record(
            &record2,
            &mut local2,
            Some(&mut genomic2),
            &context,
            &config,
            Some(&mut depth2),
        );
        let has_sub2 = local2
            .keys()
            .any(|k| k.mismatch_type.len() == 3 && k.mismatch_type[0..1] != k.mismatch_type[2..3]);
        assert!(
            !has_sub2,
            "unexpected substitution mismatches: {:?}",
            local2
        );
    }

    // ── methylation: genomic-key reference orientation ─────────────────────
    //
    // Regression coverage for the fix that keeps the genomic mismatch key in
    // reference (forward-strand) orientation even when methylation-aware
    // base adjustment operates on strand-relative (bisulfite-convention)
    // bases internally. Before the fix, a reverse-strand collapse produced a
    // genomic key mixing a strand-relative base with the true reference
    // base, e.g. reporting "C>C" at a position whose actual reference base
    // is G.

    fn methylation_config(is_methylation: bool) -> ProcessingConfig {
        ProcessingConfig {
            softclip_threshold: 0.0,
            min_base_quality: 0,
            is_methylation,
            mode_len: 0,
            min_map_quality: 0,
            required_flags: 0,
            filter_flags: 0,
            excl_flags: 0,
            use_insert_mode: false,
            position_mode: PositionMode::Read,
            overlap_mode: OverlapMode::Cut,
            min_fragment_length: 0,
            max_fragment_length: usize::MAX,
            min_read_position: 0,
            max_read_position: usize::MAX,
        }
    }

    #[test]
    fn test_compare_and_count_methylation_forward_strand_genomic_key() {
        let header = Header::new();
        let header_view = HeaderView::from_header(&header);
        // Forward strand, read1: ref C, read T at position 0 → bisulfite collapse.
        let sam_line: &[u8] = b"read1\t0\t*\t1\t60\t8M\t*\t0\t0\tTAAAAAAA\tIIIIIIII";
        let record = Record::from_sam(&header_view, sam_line).unwrap();
        let ref_seq: &[u8] = b"CAAAAAAA";

        let config = methylation_config(true);
        let seq = record.seq();
        let read_ctx = ReadContext {
            seq: &seq,
            qual: record.qual(),
            ref_seq,
            is_reverse: false,
            read_num: 1,
        };

        let mut local_counts = HashMap::new();
        let mut genomic_counts: HashMap<GenomicMismatchKey, GenomicMismatchValue> = HashMap::new();
        compare_and_count(
            &read_ctx,
            0,
            0,
            &config,
            &mut local_counts,
            Some(&mut genomic_counts),
            "chr1",
        );

        assert!(
            local_counts
                .keys()
                .any(|k| k.mismatch_type == "C>C" && k.read_num == 1),
            "expected collapsed C>C local key, got: {:?}",
            local_counts
        );
        // A methylation-collapsed mismatch is the expected bisulfite signature,
        // not a genomic variant, so it must not appear in genomic_counts at all.
        assert!(
            genomic_counts.is_empty(),
            "collapsed methylation event must not produce a genomic key, got: {:?}",
            genomic_counts.keys().collect::<Vec<_>>()
        );
    }

    #[test]
    fn test_compare_and_count_methylation_reverse_strand_read1_genomic_key_orientation() {
        let header = Header::new();
        let header_view = HeaderView::from_header(&header);
        // Reverse strand, read1: reference G, read A at position 4 (forward
        // orientation). Strand-relative this is ref C / read T for read1,
        // which methylation mode collapses. The genomic key must stay in
        // reference orientation: G>G, not the strand-relative C>C.
        let sam_line: &[u8] = b"read1\t16\t*\t1\t60\t8M\t*\t0\t0\tAAAAAAAA\tIIIIIIII";
        let record = Record::from_sam(&header_view, sam_line).unwrap();
        let ref_seq: &[u8] = b"AAAAGAAA";

        let config = methylation_config(true);
        let seq = record.seq();
        let read_ctx = ReadContext {
            seq: &seq,
            qual: record.qual(),
            ref_seq,
            is_reverse: true,
            read_num: 1,
        };

        let mut local_counts = HashMap::new();
        let mut genomic_counts: HashMap<GenomicMismatchKey, GenomicMismatchValue> = HashMap::new();
        compare_and_count(
            &read_ctx,
            4,
            4,
            &config,
            &mut local_counts,
            Some(&mut genomic_counts),
            "chr1",
        );

        assert!(
            local_counts
                .keys()
                .any(|k| k.mismatch_type == "C>C" && k.read_num == 1),
            "expected collapsed strand-relative C>C local key, got: {:?}",
            local_counts
        );
        // A methylation-collapsed mismatch is the expected bisulfite signature,
        // not a genomic variant, so it must not appear in genomic_counts at all
        // -- in either reference orientation (G>G) or strand-relative (C>C).
        assert!(
            genomic_counts.is_empty(),
            "collapsed methylation event must not produce a genomic key, got: {:?}",
            genomic_counts.keys().collect::<Vec<_>>()
        );
    }

    #[test]
    fn test_compare_and_count_methylation_reverse_strand_read2_genomic_key_orientation() {
        let header = Header::new();
        let header_view = HeaderView::from_header(&header);
        // Reverse strand, read2: reference C, read T at position 4 (forward
        // orientation). Strand-relative this is ref G / read A for read2,
        // which methylation mode collapses. The genomic key must stay in
        // reference orientation: C>C, not the strand-relative G>G.
        let sam_line: &[u8] = b"read2\t16\t*\t1\t60\t8M\t*\t0\t0\tAAAATAAA\tIIIIIIII";
        let record = Record::from_sam(&header_view, sam_line).unwrap();
        let ref_seq: &[u8] = b"AAAACAAA";

        let config = methylation_config(true);
        let seq = record.seq();
        let read_ctx = ReadContext {
            seq: &seq,
            qual: record.qual(),
            ref_seq,
            is_reverse: true,
            read_num: 2,
        };

        let mut local_counts = HashMap::new();
        let mut genomic_counts: HashMap<GenomicMismatchKey, GenomicMismatchValue> = HashMap::new();
        compare_and_count(
            &read_ctx,
            4,
            4,
            &config,
            &mut local_counts,
            Some(&mut genomic_counts),
            "chr1",
        );

        assert!(
            local_counts
                .keys()
                .any(|k| k.mismatch_type == "G>G" && k.read_num == 2),
            "expected collapsed strand-relative G>G local key, got: {:?}",
            local_counts
        );
        // A methylation-collapsed mismatch is the expected bisulfite signature,
        // not a genomic variant, so it must not appear in genomic_counts at all
        // -- in either reference orientation (C>C) or strand-relative (G>G).
        assert!(
            genomic_counts.is_empty(),
            "collapsed methylation event must not produce a genomic key, got: {:?}",
            genomic_counts.keys().collect::<Vec<_>>()
        );
    }

    #[test]
    fn test_compare_and_count_methylation_off_no_collapse() {
        // Same bisulfite-shaped mismatch as the reverse-strand read1 test
        // above, but with methylation mode disabled: no collapse should
        // occur, and the genomic key should report the raw G>A mismatch.
        let header = Header::new();
        let header_view = HeaderView::from_header(&header);
        let sam_line: &[u8] = b"read1\t16\t*\t1\t60\t8M\t*\t0\t0\tAAAAAAAA\tIIIIIIII";
        let record = Record::from_sam(&header_view, sam_line).unwrap();
        let ref_seq: &[u8] = b"AAAAGAAA";

        let config = methylation_config(false);
        let seq = record.seq();
        let read_ctx = ReadContext {
            seq: &seq,
            qual: record.qual(),
            ref_seq,
            is_reverse: true,
            read_num: 1,
        };

        let mut local_counts = HashMap::new();
        let mut genomic_counts: HashMap<GenomicMismatchKey, GenomicMismatchValue> = HashMap::new();
        compare_and_count(
            &read_ctx,
            4,
            4,
            &config,
            &mut local_counts,
            Some(&mut genomic_counts),
            "chr1",
        );

        let expected_genomic_key = GenomicMismatchKey {
            chromosome: "chr1".to_string(),
            mismatch_type: "G>A".to_string(),
            genomic_position: 4,
        };
        assert!(
            genomic_counts.contains_key(&expected_genomic_key),
            "expected uncollapsed G>A genomic key without methylation mode, got: {:?}",
            genomic_counts.keys().collect::<Vec<_>>()
        );
    }

    #[test]
    fn test_bed_filter_mode_requires_bed_file() {
        use clap::Parser;
        let err = Args::try_parse_from([
            "tasmanian-mismatch",
            "--bed-filter-mode",
            "include",
            "x.bam",
            "y.fa",
        ])
        .unwrap_err();
        assert_eq!(err.kind(), clap::error::ErrorKind::MissingRequiredArgument);

        // The default mode alone must not demand a BED file.
        assert!(Args::try_parse_from(["tasmanian-mismatch", "x.bam", "y.fa"]).is_ok());
        assert!(
            Args::try_parse_from([
                "tasmanian-mismatch",
                "-b",
                "r.bed",
                "--bed-filter-mode",
                "include",
                "x.bam",
                "y.fa",
            ])
            .is_ok()
        );
    }
}
