#!/usr/bin/env python
# -*- coding: utf-8 -*-

import os
import random

import numpy as np
import pytest
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

from iss import app, generator, util
from iss.error_models import basic, kde
from iss.util import cleanup


@pytest.fixture
def setup_and_teardown():
    yield
    cleanup(
        [
            "data/.test.iss.tmp.my_genome.0_R1.fastq",
            "data/.test.iss.tmp.my_genome.0_R2.fastq",
            "data/.test.iss.tmp.my_genome.tsv",
        ]
    )


def test_cleanup_fail():
    with pytest.raises(SystemExit):
        cleanup("data/does_not_exist")


@pytest.fixture
def with_seed():
    random.seed(42)
    np.random.seed(42)


def test_simulate_and_save(setup_and_teardown):
    err_mod = basic.BasicErrorModel(451, 0)
    ref_genome = SeqRecord(Seq(str("AAAAACCCCC" * 100)), id="my_genome", description="test genome")
    forward_handle = open("data/.test.iss.tmp.my_genome.0_R1.fastq", "w")
    reverse_handle = open("data/.test.iss.tmp.my_genome.0_R2.fastq", "w")
    mutations_handle = open("data/.test.iss.tmp.my_genome.tsv", "w")
    generator.simulate_reads(
        ref_genome, err_mod, 1000, 0, forward_handle, reverse_handle, mutations_handle, "metagenomics", gc_bias=True
    )


def test_simulate_and_save_short(setup_and_teardown):
    err_mod = basic.BasicErrorModel()
    ref_genome = SeqRecord(Seq(str("AACCC" * 100)), id="my_genome", description="test genome")
    forward_handle = open("data/.test.iss.tmp.my_genome.0_R1.fastq", "w")
    reverse_handle = open("data/.test.iss.tmp.my_genome.0_R2.fastq", "w")
    mutations_handle = open("data/.test.iss.tmp.my_genome.tsv", "w")
    generator.simulate_reads(
        ref_genome, err_mod, 1000, 0, forward_handle, reverse_handle, mutations_handle, "metagenomics", gc_bias=True
    )


def test_small_input():
    with pytest.raises(AssertionError):
        err_mod = kde.KDErrorModel("data/ecoli.npz")
        ref_genome = SeqRecord(Seq(str("AAAAACCCCC")), id="my_genome", description="test genome")

        generator.simulate_read(ref_genome, err_mod, 1, 0, "metagenomics")


def test_basic(with_seed):
    err_mod = basic.BasicErrorModel(450, 0)
    ref_genome = SeqRecord(Seq(str("AAAAACCCCC" * 100)), id="my_genome", description="test genome")
    read_tuple = generator.simulate_read(ref_genome, err_mod, 1, 0, "metagenomics")
    big_read = "".join(str(read_tuple[0].seq) + str(read_tuple[1].seq))
    assert big_read[-15:] == "TTTTGGGGGTTTTTG"


def test_kde(with_seed):
    err_mod = kde.KDErrorModel("data/ecoli.npz")
    ref_genome = SeqRecord(Seq(str("CGTTTCAACC" * 400)), id="my_genome", description="test genome")
    read_tuple = generator.simulate_read(ref_genome, err_mod, 1, 0, "metagenomics")
    big_read = "".join(str(read_tuple[0].seq) + str(read_tuple[1].seq))
    assert big_read[:15] == "CCGTTTCAACCCGTT"


def test_kde_short(with_seed):
    err_mod = kde.KDErrorModel("data/ecoli.npz", 1000, 10)
    ref_genome = SeqRecord(Seq(str("AAACC" * 100)), id="my_genome", description="test genome")
    read_tuple = generator.simulate_read(ref_genome, err_mod, 1, 0, "metagenomics")
    big_read = "".join(str(read_tuple[0].seq) + str(read_tuple[1].seq))
    assert big_read == "ACCAAACCAAACCAAACCAAGGTTTGGTTTGGTTTGGTAT"


def test_amp(with_seed):
    err_mod = kde.KDErrorModel(os.path.join(os.path.dirname(__file__), "../profiles/MiSeq"), 1000, 10)
    ref_genome = SeqRecord(
        Seq(
            (
                "TTTAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA"
                "AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA"
                "AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA"
                "AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAGG"
                "CCAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA"
                "AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA"
                "AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA"
                "AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAATTT"
            )
        ),
        id="my_amplicon",
        description="test amplicon",
    )
    read_tuple = generator.simulate_read(ref_genome, err_mod, 1, 0, "amplicon")
    assert len(read_tuple[0].seq) == 301
    assert read_tuple[0].seq.startswith("TTTAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA")
    assert len(read_tuple[1].seq) == 301
    assert read_tuple[1].seq.startswith("AAATTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTCT")


@pytest.fixture
def genome_records():
    return [
        SeqRecord(Seq("A" * 1000), id="genome_1"),
        SeqRecord(Seq("C" * 500), id="genome_2"),
        SeqRecord(Seq("G" * 250), id="genome_3"),
    ]


def work_pairs(chunks):
    """Total read pairs per record id across all chunks"""
    pairs = {}
    for chunk in chunks:
        for record, n_pairs, _ in chunk:
            pairs[record.id] = pairs.get(record.id, 0) + n_pairs
    return pairs


def test_work_divider_readcount(genome_records):
    readcount_dic = {"genome_1": 100, "genome_2": 40, "genome_3": 20}
    chunks = list(
        generator.generate_work_divider(
            genome_records, readcount_dic, None, 160, None, None, basic.BasicErrorModel(), "out", 30
        )
    )
    assert work_pairs(chunks) == {"genome_1": 50, "genome_2": 20, "genome_3": 10}
    # chunks are filled up to chunk_size and only the last one can be smaller
    sizes = [sum(n_pairs for _, n_pairs, _ in chunk) for chunk in chunks]
    assert sizes == [30, 30, 20]


def test_work_divider_abundance(genome_records):
    abundance_dic = {"genome_1": 0.5, "genome_2": 0.25, "genome_3": 0.25}
    chunks = list(
        generator.generate_work_divider(
            genome_records, None, abundance_dic, 1000, None, None, basic.BasicErrorModel(), "out", 1000
        )
    )
    assert work_pairs(chunks) == {"genome_1": 250, "genome_2": 125, "genome_3": 125}


def test_load_coverage_file(tmp_path):
    # issue #276: the coverage file must define the number of reads per genome
    coverage_file = tmp_path / "coverage.txt"
    coverage_file.write_text("genome_A\t100\ngenome_T\t200\n")
    readcount_dic, abundance_dic = generator.load_readcount_or_abundance(
        None,
        None,
        str(coverage_file),
        None,
        None,
        None,
        None,
        "data/genomes.fasta",
        None,
        None,
        basic.BasicErrorModel(),
    )
    assert abundance_dic is None
    assert readcount_dic == {"genome_A": 100 * 1460 // 125, "genome_T": 200 * 640 // 125}


def test_load_genomes(tmp_path):
    output = str(tmp_path / "out")
    genome_list, genome_file = generator.load_genomes(["data/genomes.fasta"], None, None, None, output, None)
    assert genome_list == ["genome_A", "genome_T", "genome_GC", "genome_ATCG", "genome_TA"]
    assert genome_file == output + ".iss.tmp.genomes.fasta"


@pytest.mark.parametrize("cpus", [1, 2])
def test_generate_reads_keeps_rounded_pairs(tmp_path, monkeypatch, cpus):
    # 3 reads per genome = 1.5 pairs, rounded up to 2: all 10 pairs must be written
    # even though n_reads // 2 is only 7
    readcount_file = tmp_path / "readcounts.txt"
    readcount_file.write_text("".join(f"{genome}\t3\n" for genome in util.count_records("data/genomes.fasta")))
    output = str(tmp_path / "out")
    monkeypatch.setattr(
        "sys.argv",
        ["iss", "generate", "-g", "data/genomes.fasta", "--readcount_file", str(readcount_file)]
        + ["--mode", "basic", "--cpus", str(cpus), "--seed", "42", "-o", output],
    )
    app.main()
    for mate in ("R1", "R2"):
        assert len(list(SeqIO.parse(f"{output}_{mate}.fastq", "fastq"))) == 10
