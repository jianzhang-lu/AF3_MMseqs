# Copyright 2024 DeepMind Technologies Limited
#
# AlphaFold 3 source code is licensed under CC BY-NC-SA 4.0. To view a copy of
# this license, visit https://creativecommons.org/licenses/by-nc-sa/4.0/
#
# To request access to the AlphaFold 3 model parameters, follow the process set
# out at https://github.com/google-deepmind/alphafold3. You may only use these
# if received directly from Google. Use is subject to terms of use available at
# https://github.com/google-deepmind/alphafold3/blob/main/WEIGHTS_TERMS_OF_USE.md

"""Functions for running the MSA and template tools for the AlphaFold model."""

from collections.abc import Sequence
from concurrent import futures
import dataclasses
import datetime
import functools
import logging
import time

from alphafold3.common import folding_input
from alphafold3.constants import mmcif_names
from alphafold3.data import msa
from alphafold3.data import msa_config
from alphafold3.data import structure_stores
from alphafold3.data import templates as templates_lib


# Cache to avoid re-running template search for the same sequence in homomers.
@functools.cache
def _get_protein_templates(
        sequence: str,
        input_msa_a3m: str,
        run_template_search: bool,
        templates_config: msa_config.TemplatesConfig,
        custom_templates_config: msa_config.TemplatesConfig,
        pdb_database_path: str,
        custom_template_cif_dir: str | None,
) -> templates_lib.Templates:
    """Searches for templates for a single protein chain."""
    if run_template_search:
        templates_start_time = time.time()

        # Detect whether to use default template DB or custom one
        if custom_template_cif_dir is None:
            logging.info('Getting protein templates for sequence %s with default databases', sequence)
            protein_templates = templates_lib.Templates.from_seq_and_a3m(
                query_sequence=sequence,
                msa_a3m=input_msa_a3m,
                max_template_date=templates_config.filter_config.max_template_date,
                database_path=templates_config.template_tool_config.database_path,
                hmmsearch_config=templates_config.template_tool_config.hmmsearch_config,
                max_a3m_query_sequences=None,
                chain_poly_type=mmcif_names.PROTEIN_CHAIN,
                structure_store=structure_stores.StructureStore(pdb_database_path),
                filter_config=templates_config.filter_config,
            )
            logging.info(
                'Getting protein templates took %.2f seconds for sequence %s using default databases',
                time.time() - templates_start_time,
                sequence,
            )
        else:
            logging.info('Getting protein templates for sequence %s with custom databases', sequence)
            protein_templates = templates_lib.Templates.from_seq_and_a3m(
                query_sequence=sequence,
                msa_a3m=input_msa_a3m,
                max_template_date=custom_templates_config.filter_config.max_template_date,
                database_path=custom_templates_config.template_tool_config.database_path,
                hmmsearch_config=custom_templates_config.template_tool_config.hmmsearch_config,
                max_a3m_query_sequences=None,
                chain_poly_type=mmcif_names.PROTEIN_CHAIN,
                structure_store=structure_stores.StructureStore(custom_template_cif_dir),
                filter_config=custom_templates_config.filter_config,
            )
            logging.info(
                'Getting protein templates took %.2f seconds for sequence %s using custom databases',
                time.time() - templates_start_time,
                sequence,
            )

    else:
        logging.info('Skipping template search for sequence %s', sequence)
        protein_templates = templates_lib.Templates(
            query_sequence=sequence,
            hits=[],
            max_template_date=templates_config.filter_config.max_template_date,
            structure_store=structure_stores.StructureStore(pdb_database_path),
        )
    return protein_templates


# Cache to avoid re-running the MSA tools for the same sequence in homomers.
# Modification: the _get_protein_msa_and_templates_unpaired_only method has been added to create only unpaired MSAs.
@functools.cache
def _get_protein_msa_and_templates_unpaired_only(
        sequence: str,
        run_template_search: bool,
        default_msa_database: tuple,
        custom_msa_database_path: tuple[str, ...] | None,
        uniref90_msa_config: msa_config.RunConfig,
        mgnify_msa_config: msa_config.RunConfig,
        small_bfd_msa_config: msa_config.RunConfig,
        uniprot_msa_config: msa_config.RunConfig,
        custom_msa_configs: tuple[msa_config.RunConfig, ...],
        templates_config: msa_config.TemplatesConfig,
        custom_templates_config: msa_config.TemplatesConfig,
        pdb_database_path: str,
        custom_template_cif_dir: str | None,
) -> tuple[msa.Msa, msa.Msa, templates_lib.Templates]:
    
    custom_msa_database_path = tuple(custom_msa_database_path) if custom_msa_database_path else None
    
    """Processes a single protein chain."""
    logging.info('Getting protein MSAs for sequence %s', sequence)
    msa_start_time = time.time()

    with futures.ThreadPoolExecutor(max_workers=4) as executor:
        custom_msas = []
        if custom_msa_database_path is not None:
            print("Custom databases will be used for MSA generation")
            db_count = 0
            for db_path in custom_msa_database_path:
                if db_path:
                    print(f"Detect custom database path: {db_path}")
                    custom_msa_future = executor.submit(
                        msa.get_msa,
                        target_sequence=sequence,
                        run_config=custom_msa_configs[db_count],
                        chain_poly_type=mmcif_names.PROTEIN_CHAIN,
                        )
                    custom_msas.append(custom_msa_future)
                db_count += 1

        custom_msa = msa.Msa.from_empty(
                query_sequence=sequence,
                chain_poly_type=mmcif_names.PROTEIN_CHAIN)
        
        for future in custom_msas:
            if future:
                custom_msa = msa.Msa.from_multiple_msas(
                    [custom_msa, future.result()],
                    deduplicate=True
                )

        # Handle default databases
        if "na" in default_msa_database:
            print("None of the default databases will be used for MSA generation")
        if "sm" in default_msa_database:
            print("Small BFD database will be used for MSA generation")
            small_bfd_msa_future = executor.submit(
                msa.get_msa,
                target_sequence=sequence,
                run_config=small_bfd_msa_config,
                chain_poly_type=mmcif_names.PROTEIN_CHAIN,
            )
            small_bfd_msa = small_bfd_msa_future.result()
        else:
            small_bfd_msa = msa.Msa.from_empty(
                query_sequence=sequence,
                chain_poly_type=mmcif_names.PROTEIN_CHAIN)

        if "ur" in default_msa_database:
            print("Uniref90 database will be used for MSA generation")
            uniref90_msa_future = executor.submit(
                msa.get_msa,
                target_sequence=sequence,
                run_config=uniref90_msa_config,
                chain_poly_type=mmcif_names.PROTEIN_CHAIN,
            )
            uniref90_msa = uniref90_msa_future.result()
        else:
            uniref90_msa = msa.Msa.from_empty(
                query_sequence=sequence,
                chain_poly_type=mmcif_names.PROTEIN_CHAIN)

        if "up" in default_msa_database:
            print("UniProt database will be used for MSA generation")
            uniprot_msa_future = executor.submit(
                msa.get_msa,
                target_sequence=sequence,
                run_config=uniprot_msa_config,
                chain_poly_type=mmcif_names.PROTEIN_CHAIN,
            )
            uniprot_msa = uniprot_msa_future.result()
        else:
            uniprot_msa = msa.Msa.from_empty(
                query_sequence=sequence,
                chain_poly_type=mmcif_names.PROTEIN_CHAIN)

        if "mg" in default_msa_database:
            print("Mgnify database will be used for MSA generation")
            mgnify_msa_future = executor.submit(
                msa.get_msa,
                target_sequence=sequence,
                run_config=mgnify_msa_config,
                chain_poly_type=mmcif_names.PROTEIN_CHAIN,
            )
            mgnify_msa = mgnify_msa_future.result()
        else:
            mgnify_msa = msa.Msa.from_empty(
                query_sequence=sequence,
                chain_poly_type=mmcif_names.PROTEIN_CHAIN)

    logging.info(
        'Getting protein MSAs took %.2f seconds for sequence %s',
        time.time() - msa_start_time,
        sequence,
    )

    logging.info('Deduplicating MSAs for sequence %s', sequence)
    msa_dedupe_start_time = time.time()

    unpaired_msas = [uniref90_msa, small_bfd_msa, mgnify_msa, uniprot_msa, custom_msa]
    paired_msas = []

    with futures.ThreadPoolExecutor() as executor:
        unpaired_protein_msa_future = executor.submit(
            msa.Msa.from_multiple_msas,
            msas=unpaired_msas,
            deduplicate=True,
        )
    unpaired_protein_msa = unpaired_protein_msa_future.result()
    paired_protein_msa = ""

    logging.info(
        'Deduplicating MSAs took %.2f seconds for sequence %s',
        time.time() - msa_dedupe_start_time,
        sequence,
    )

    protein_templates = _get_protein_templates(
        sequence=sequence,
        input_msa_a3m=unpaired_protein_msa.to_a3m(),
        run_template_search=run_template_search,
        templates_config=templates_config,
        custom_templates_config=custom_templates_config,
        pdb_database_path=pdb_database_path,
        custom_template_cif_dir=custom_template_cif_dir,
    )

    return unpaired_protein_msa, paired_protein_msa, protein_templates


# Cache to avoid re-running the Nhmmer for the same sequence in homomers.
@functools.cache
def _get_rna_msa(
    sequence: str,
    nt_rna_msa_config: msa_config.NhmmerConfig,
    rfam_msa_config: msa_config.NhmmerConfig,
    rnacentral_msa_config: msa_config.NhmmerConfig,
) -> msa.Msa:
  """Processes a single RNA chain."""
  logging.info('Getting RNA MSAs for sequence %s', sequence)
  rna_msa_start_time = time.time()
  # Run various MSA tools in parallel. Use a ThreadPoolExecutor because
  # they're not blocked by the GIL, as they're sub-shelled out.
  with futures.ThreadPoolExecutor() as executor:
    nt_rna_msa_future = executor.submit(
        msa.get_msa,
        target_sequence=sequence,
        run_config=nt_rna_msa_config,
        chain_poly_type=mmcif_names.RNA_CHAIN,
    )
    rfam_msa_future = executor.submit(
        msa.get_msa,
        target_sequence=sequence,
        run_config=rfam_msa_config,
        chain_poly_type=mmcif_names.RNA_CHAIN,
    )
    rnacentral_msa_future = executor.submit(
        msa.get_msa,
        target_sequence=sequence,
        run_config=rnacentral_msa_config,
        chain_poly_type=mmcif_names.RNA_CHAIN,
    )
  nt_rna_msa = nt_rna_msa_future.result()
  rfam_msa = rfam_msa_future.result()
  rnacentral_msa = rnacentral_msa_future.result()
  logging.info(
      'Getting RNA MSAs took %.2f seconds for sequence %s',
      time.time() - rna_msa_start_time,
      sequence,
  )

  return msa.Msa.from_multiple_msas(
      msas=[rfam_msa, rnacentral_msa, nt_rna_msa],
      deduplicate=True,
  )


@dataclasses.dataclass(frozen=True, slots=True, kw_only=True)
class DataPipelineConfig:
    """The configuration for the data pipeline.

  Attributes:
    jackhmmer_binary_path: Jackhmmer binary path, used for protein MSA search.
    nhmmer_binary_path: Nhmmer binary path, used for RNA MSA search.
    hmmalign_binary_path: Hmmalign binary path, used to align hits to the query profile.
    hmmsearch_binary_path: Hmmsearch binary path, used for template search.
    hmmbuild_binary_path: Hmmbuild binary path, used to build HMM profile from raw MSA in template search.
    mmseqs2_binary_path: Path to the MMseqs2 binary.

    small_bfd_database_path: Small BFD database path, used for protein MSA search.
    mgnify_database_path: Mgnify database path, used for protein MSA search.
    uniprot_cluster_annot_database_path: Uniprot database path, used for protein paired MSA search.
    uniref90_database_path: UniRef90 database path, used for MSA search and template search.

    ntrna_database_path: NT-RNA database path, used for RNA MSA search.
    rfam_database_path: Rfam database path, used for RNA MSA search.
    rna_central_database_path: RNAcentral database path, used for RNA MSA search.
    seqres_database_path: PDB sequence database path, used for template search.
    pdb_database_path: PDB database directory with mmCIF files path, used for template search.

    jackhmmer_n_cpu: Number of CPUs to use for Jackhmmer.
    nhmmer_n_cpu: Number of CPUs to use for Nhmmer.
    max_template_date: The latest date of templates to use.
    mmseqs2_n_cpu: Number of CPUs to use for MMseqs2.
    msa_tool: Tool to use for MSA generation (mmseqs2 or jackhmmer).
    mmseqs2_gpu_devices: List of GPU devices to use for MMseqs2 searches.
    mmseqs2_mode: MMseqs2 pipeline mode ('normal' or 'fast').
  """

    # Binary paths.
    jackhmmer_binary_path: str
    nhmmer_binary_path: str
    hmmalign_binary_path: str
    hmmsearch_binary_path: str
    hmmbuild_binary_path: str
    mmseqs2_binary_path: str

    # Protein Databases.
    small_bfd_database_path: str
    mgnify_database_path: str
    uniprot_cluster_annot_database_path: str
    uniref90_database_path: str

    # Nhmmer databases.
    ntrna_database_path: str
    rfam_database_path: str
    rna_central_database_path: str

    # Template search databases.
    seqres_database_path: str
    pdb_database_path: str
    max_template_date: datetime.date

    # Optional configuration for MSA tools.
    jackhmmer_n_cpu: int = 8
    nhmmer_n_cpu: int = 2
    mmseqs2_n_cpu: int = 16
    msa_tool: str = "mmseqs2"
    mmseqs2_gpu_devices: tuple[str, ...] | None = None
    mmseqs2_mode: str = "normal"
    num_iter: int = 3

    # Args for custom version
    template_search: bool = True
    default_msa_database: tuple[str, ...]
    custom_msa_database_path: tuple[str, ...] | None = None
    custom_template_fasta_path: str | None = None
    custom_template_cif_dir: str | None = None


class DataPipeline:
  """Runs the alignment tools and assembles the input features."""

  def __init__(self, data_pipeline_config: DataPipelineConfig):
        """Initializes the data pipeline with default configurations."""
        self._uniref90_msa_config = msa.get_protein_msa_config(
            data_pipeline_config,
            data_pipeline_config.uniref90_database_path,
        )
        self._mgnify_msa_config = msa.get_protein_msa_config(
            data_pipeline_config,
            data_pipeline_config.mgnify_database_path,
        )
        self._small_bfd_msa_config = msa.get_protein_msa_config(
            data_pipeline_config,
            data_pipeline_config.small_bfd_database_path,
        )
        self._uniprot_msa_config = msa.get_protein_msa_config(
            data_pipeline_config,
            data_pipeline_config.uniprot_cluster_annot_database_path,
        )

        self._custom_msa_configs = []
        if data_pipeline_config.custom_msa_database_path is not None:
            for db_path in data_pipeline_config.custom_msa_database_path:
                if db_path:
                    self._custom_msa_configs.append(
                        msa.get_protein_msa_config(data_pipeline_config, db_path))

        self._nt_rna_msa_config = msa_config.RunConfig(
            config=msa_config.NhmmerConfig(
                binary_path=data_pipeline_config.nhmmer_binary_path,
                hmmalign_binary_path=data_pipeline_config.hmmalign_binary_path,
                hmmbuild_binary_path=data_pipeline_config.hmmbuild_binary_path,
                database_config=msa_config.DatabaseConfig(
                    name='nt_rna',
                    path=data_pipeline_config.ntrna_database_path,
                ),
                n_cpu=data_pipeline_config.nhmmer_n_cpu,
                e_value=1e-3,
                alphabet='rna',
                max_sequences=10_000,
            ),
            chain_poly_type=mmcif_names.RNA_CHAIN,
            crop_size=None,
        )
        self._rfam_msa_config = msa_config.RunConfig(
            config=msa_config.NhmmerConfig(
                binary_path=data_pipeline_config.nhmmer_binary_path,
                hmmalign_binary_path=data_pipeline_config.hmmalign_binary_path,
                hmmbuild_binary_path=data_pipeline_config.hmmbuild_binary_path,
                database_config=msa_config.DatabaseConfig(
                    name='rfam_rna',
                    path=data_pipeline_config.rfam_database_path,
                ),
                n_cpu=data_pipeline_config.nhmmer_n_cpu,
                e_value=1e-3,
                alphabet='rna',
                max_sequences=10_000,
            ),
            chain_poly_type=mmcif_names.RNA_CHAIN,
            crop_size=None,
        )
        self._rnacentral_msa_config = msa_config.RunConfig(
            config=msa_config.NhmmerConfig(
                binary_path=data_pipeline_config.nhmmer_binary_path,
                hmmalign_binary_path=data_pipeline_config.hmmalign_binary_path,
                hmmbuild_binary_path=data_pipeline_config.hmmbuild_binary_path,
                database_config=msa_config.DatabaseConfig(
                    name='rna_central_rna',
                    path=data_pipeline_config.rna_central_database_path,
                ),
                n_cpu=data_pipeline_config.nhmmer_n_cpu,
                e_value=1e-3,
                alphabet='rna',
                max_sequences=10_000,
            ),
            chain_poly_type=mmcif_names.RNA_CHAIN,
            crop_size=None,
        )

        self._template_search = data_pipeline_config.template_search
        self._templates_config = msa_config.TemplatesConfig(
            template_tool_config=msa_config.TemplateToolConfig(
                database_path=data_pipeline_config.seqres_database_path,
                chain_poly_type=mmcif_names.PROTEIN_CHAIN,
                hmmsearch_config=msa_config.HmmsearchConfig(
                    hmmsearch_binary_path=data_pipeline_config.hmmsearch_binary_path,
                    hmmbuild_binary_path=data_pipeline_config.hmmbuild_binary_path,
                    filter_f1=0.1,
                    filter_f2=0.1,
                    filter_f3=0.1,
                    e_value=100,
                    inc_e=100,
                    dom_e=100,
                    incdom_e=100,
                    alphabet='amino',
                ),
            ),
            filter_config=msa_config.TemplateFilterConfig(
                max_subsequence_ratio=0.95,
                min_align_ratio=0.1,
                min_hit_length=10,
                deduplicate_sequences=True,
                max_hits=4,
                max_template_date=data_pipeline_config.max_template_date,
            ),
        )

        self._custom_templates_config = msa_config.TemplatesConfig(
            template_tool_config=msa_config.TemplateToolConfig(
                database_path=data_pipeline_config.custom_template_fasta_path,
                chain_poly_type=mmcif_names.PROTEIN_CHAIN,
                hmmsearch_config=msa_config.HmmsearchConfig(
                    hmmsearch_binary_path=data_pipeline_config.hmmsearch_binary_path,
                    hmmbuild_binary_path=data_pipeline_config.hmmbuild_binary_path,
                    filter_f1=0.1,
                    filter_f2=0.1,
                    filter_f3=0.1,
                    e_value=100,
                    inc_e=100,
                    dom_e=100,
                    incdom_e=100,
                    alphabet='amino',
                ),
            ),
            filter_config=msa_config.TemplateFilterConfig(
                max_subsequence_ratio=0.95,
                min_align_ratio=0.1,
                min_hit_length=10,
                deduplicate_sequences=True,
                max_hits=4,
                max_template_date=data_pipeline_config.max_template_date,
            ),
        )
        self._pdb_database_path = data_pipeline_config.pdb_database_path
        self._custom_template_cif_dir = data_pipeline_config.custom_template_cif_dir
        self._default_msa_database = data_pipeline_config.default_msa_database
        self._custom_msa_database_path = data_pipeline_config.custom_msa_database_path

  def process_protein_chain(
      self, chain: folding_input.ProteinChain
  ) -> folding_input.ProteinChain:
    """Processes a single protein chain."""
    
    if "na" in self._default_msa_database and self._custom_msa_database_path is None:
      raise ValueError(
          'If you do not want to use any default databases for MSA search, you must'
          ' specify the custom MSA database path.'
      )

    if "na" in self._default_msa_database and len(self._default_msa_database) > 1:
      raise ValueError(
          'If you do not want to use any default databases for MSA search, you cannot'
          ' specify other default databases.'
      )
            
    has_unpaired_msa = chain.unpaired_msa is not None
    has_paired_msa = chain.paired_msa is not None
    has_templates = not self._template_search
    
    #Modification: An additional statement has been added that accesses a version of the _get_protein_msa_and_templates function that does not return paired MSAs
    if not has_unpaired_msa and not has_paired_msa and not chain.templates:
      
      # MSA None - search. Templates either [] - don't search, or None - search.
      unpaired_msa, _, template_hits = _get_protein_msa_and_templates_unpaired_only(
        sequence=chain.sequence,
        run_template_search=not has_templates,  # Skip template search if [].
        default_msa_database=tuple(self._default_msa_database),
        custom_msa_database_path=self._custom_msa_database_path,
        uniref90_msa_config=self._uniref90_msa_config,
        mgnify_msa_config=self._mgnify_msa_config,
        small_bfd_msa_config=self._small_bfd_msa_config,
        uniprot_msa_config=self._uniprot_msa_config,
        custom_msa_configs=tuple(self._custom_msa_configs),
        templates_config=self._templates_config,
        custom_templates_config=self._custom_templates_config,
        pdb_database_path=self._pdb_database_path,
        custom_template_cif_dir=self._custom_template_cif_dir
      )
      
      unpaired_msa = unpaired_msa.to_a3m()
      empty_msa = msa.Msa.from_empty(
          query_sequence=chain.sequence,
          chain_poly_type=mmcif_names.PROTEIN_CHAIN,
      ).to_a3m()
      paired_msa = empty_msa
      logging.info('Using empty paired MSA for protein chain %s', chain.id)
      logging.info('Using only unpaired MSAs')

      templates = [
          folding_input.Template(
              mmcif=struc.to_mmcif(),
              query_to_template_map=hit.query_to_hit_mapping,
          )
          for hit, struc in template_hits.get_hits_with_structures()
      ]

    elif has_unpaired_msa and has_paired_msa and not has_templates:
      # Has MSA, but doesn't have templates. Search for templates only.
      empty_msa = msa.Msa.from_empty(
          query_sequence=chain.sequence,
          chain_poly_type=mmcif_names.PROTEIN_CHAIN,
      ).to_a3m()
      unpaired_msa = chain.unpaired_msa or empty_msa
      paired_msa = chain.paired_msa or empty_msa
      template_hits = _get_protein_templates(
          sequence=chain.sequence,
          input_msa_a3m=unpaired_msa,
          run_template_search=True,
          templates_config=self._templates_config,
          custom_templates_config=self._custom_templates_config,
          pdb_database_path=self._pdb_database_path,
          custom_template_cif_dir=self._custom_template_cif_dir,
      )
      templates = [
          folding_input.Template(
              mmcif=struc.to_mmcif(),
              query_to_template_map=hit.query_to_hit_mapping,
          )
          for hit, struc in template_hits.get_hits_with_structures()
      ]
    else:
      # Has MSA and templates, don't search for anything.
      if not has_unpaired_msa or not has_paired_msa or not has_templates:
        raise ValueError(
            f'Protein chain {chain.id} has unpaired MSA, paired MSA, or'
            ' templates set only partially. If you want to run the pipeline'
            ' with custom MSA/templates, you need to set all of them. You can'
            ' set MSA to empty string and templates to empty list to signify'
            ' that they should not be used and searched for.'
        )
      logging.info(
          'Skipping MSA and template search for protein chain %s because it '
          'already has MSAs and templates.',
          chain.id,
      )
      if not chain.unpaired_msa:
        logging.info('Using empty unpaired MSA for protein chain %s', chain.id)
      if not chain.paired_msa:
        logging.info('Using empty paired MSA for protein chain %s', chain.id)
      if not chain.templates:
        logging.info('Using no templates for protein chain %s', chain.id)
      empty_msa = msa.Msa.from_empty(
          query_sequence=chain.sequence,
          chain_poly_type=mmcif_names.PROTEIN_CHAIN,
      ).to_a3m()
      unpaired_msa = chain.unpaired_msa or empty_msa
      paired_msa = chain.paired_msa or empty_msa
      templates = chain.templates

    return folding_input.ProteinChain(
        id=chain.id,
        sequence=chain.sequence,
        ptms=chain.ptms,
        unpaired_msa=unpaired_msa,
        paired_msa=paired_msa,
        templates=templates,
    )

  def process_rna_chain(
      self, chain: folding_input.RnaChain
  ) -> folding_input.RnaChain:
    """Processes a single RNA chain."""
    if chain.unpaired_msa is not None:
      # Don't run MSA tools if the chain already has an MSA.
      logging.info(
          'Skipping MSA search for RNA chain %s because it already has MSA.',
          chain.id,
      )
      if not chain.unpaired_msa:
        logging.info('Using empty unpaired MSA for RNA chain %s', chain.id)
      empty_msa = msa.Msa.from_empty(
          query_sequence=chain.sequence, chain_poly_type=mmcif_names.RNA_CHAIN
      ).to_a3m()
      unpaired_msa = chain.unpaired_msa or empty_msa
    else:
      unpaired_msa = _get_rna_msa(
          sequence=chain.sequence,
          nt_rna_msa_config=self._nt_rna_msa_config,
          rfam_msa_config=self._rfam_msa_config,
          rnacentral_msa_config=self._rnacentral_msa_config,
      ).to_a3m()
    return dataclasses.replace(chain, unpaired_msa=unpaired_msa)

  def process(self, fold_input: folding_input.Input) -> folding_input.Input:
    """Runs MSA and template tools and returns a new Input with the results."""
    processed_chains = []
    for chain in fold_input.chains:
      print(f'Processing chain {chain.id}')
      process_chain_start_time = time.time()
      match chain:
        case folding_input.ProteinChain():
          processed_chains.append(self.process_protein_chain(chain))
        case folding_input.RnaChain():
          processed_chains.append(self.process_rna_chain(chain))
        case _:
          processed_chains.append(chain)
      print(
          f'Processing chain {chain.id} took'
          f' {time.time() - process_chain_start_time:.2f} seconds',
      )

    return dataclasses.replace(fold_input, chains=processed_chains)

  def process_batch(
      self, fold_inputs: Sequence[folding_input.Input]
  ) -> Sequence[folding_input.Input]:
    """Process multiple fold inputs with batched MMseqs2 MSA search.

    This accelerates the data pipeline when the caller submits multiple inputs
    (e.g. `run_intermediate.py --input_dir ...`) by:
      1) Writing all unique protein sequences into one FASTA
      2) Running MMseqs2 once per database
      3) Distributing MSA results back to each fold input / chain
    """
    if not fold_inputs:
      return []

    # Batch mode only applies when using MMseqs2 for protein MSAs.
    if not isinstance(self._uniref90_msa_config.config, msa_config.MMseqs2Config):
      logging.info("Batch MSA requires MMseqs2; falling back to sequential processing.")
      return [self.process(fi) for fi in fold_inputs]

    if "na" in self._default_msa_database and self._custom_msa_database_path is None:
      raise ValueError(
          'If you do not want to use any default databases for MSA search, you must'
          ' specify the custom MSA database path.'
      )
    if "na" in self._default_msa_database and len(self._default_msa_database) > 1:
      raise ValueError(
          'If you do not want to use any default databases for MSA search, you cannot'
          ' specify other default databases.'
      )

    # Collect unique sequences that require MSA search.
    unique_sequences: list[str] = []
    seq_to_index: dict[str, int] = {}
    for fold_input in fold_inputs:
      for chain in fold_input.chains:
        if isinstance(chain, folding_input.ProteinChain):
          has_unpaired_msa = chain.unpaired_msa is not None
          has_paired_msa = chain.paired_msa is not None
          if (not has_unpaired_msa) and (not has_paired_msa) and (not chain.templates):
            seq = chain.sequence
            if seq not in seq_to_index:
              seq_to_index[seq] = len(unique_sequences)
              unique_sequences.append(seq)

    if not unique_sequences:
      logging.info("No protein sequences need MSA search; falling back to sequential processing.")
      return [self.process(fi) for fi in fold_inputs]

    logging.info(
        "Batch MSA: collected %d unique protein sequences from %d fold inputs.",
        len(unique_sequences),
        len(fold_inputs),
    )

    # Helper to run a batched MMseqs2 query for one database RunConfig.
    def _batch_query_a3m(run_cfg: msa_config.RunConfig) -> list[str]:
      tool = msa.get_msa_tool(run_cfg.config)
      if not hasattr(tool, "query_many"):
        raise ValueError("MMseqs2 tool does not support batch querying (query_many).")
      results = tool.query_many(unique_sequences)  # type: ignore[attr-defined]
      return [r.a3m for r in results]

    # Run batch MSA searches per database (only those enabled).
    a3m_by_db: dict[str, list[str]] = {}
    if "sm" in self._default_msa_database:
      a3m_by_db["sm"] = _batch_query_a3m(self._small_bfd_msa_config)
    if "ur" in self._default_msa_database:
      a3m_by_db["ur"] = _batch_query_a3m(self._uniref90_msa_config)
    if "up" in self._default_msa_database:
      a3m_by_db["up"] = _batch_query_a3m(self._uniprot_msa_config)
    if "mg" in self._default_msa_database:
      a3m_by_db["mg"] = _batch_query_a3m(self._mgnify_msa_config)

    # Custom databases: run each and then merge into a single custom MSA per sequence.
    custom_a3ms: list[list[str]] = []
    if self._custom_msa_database_path is not None:
      for run_cfg in self._custom_msa_configs:
        custom_a3ms.append(_batch_query_a3m(run_cfg))

    # Build per-sequence Msa objects for each DB.
    empty_msa_by_seq = [
        msa.Msa.from_empty(query_sequence=seq, chain_poly_type=mmcif_names.PROTEIN_CHAIN)
        for seq in unique_sequences
    ]

    msa_by_seq_and_db: dict[str, list[msa.Msa]] = {}
    for db_key in ("ur", "sm", "mg", "up"):
      if db_key in a3m_by_db:
        msa_by_seq_and_db[db_key] = [
            msa.Msa.from_a3m(
                query_sequence=seq,
                chain_poly_type=mmcif_names.PROTEIN_CHAIN,
                a3m=a3m_by_db[db_key][i],
                deduplicate=False,
            )
            for i, seq in enumerate(unique_sequences)
        ]
      else:
        msa_by_seq_and_db[db_key] = empty_msa_by_seq

    # Custom merged MSA per sequence.
    merged_custom_msa_by_seq: list[msa.Msa] = list(empty_msa_by_seq)
    if custom_a3ms:
      for db_a3ms in custom_a3ms:
        for i, seq in enumerate(unique_sequences):
          custom_msa_i = msa.Msa.from_a3m(
              query_sequence=seq,
              chain_poly_type=mmcif_names.PROTEIN_CHAIN,
              a3m=db_a3ms[i],
              deduplicate=False,
          )
          merged_custom_msa_by_seq[i] = msa.Msa.from_multiple_msas(
              [merged_custom_msa_by_seq[i], custom_msa_i],
              deduplicate=True,
          )

    processed_fold_inputs: list[folding_input.Input] = []
    for fold_input in fold_inputs:
      processed_chains = []
      for chain in fold_input.chains:
        match chain:
          case folding_input.ProteinChain():
            has_unpaired_msa = chain.unpaired_msa is not None
            has_paired_msa = chain.paired_msa is not None
            has_templates = not self._template_search
            if (not has_unpaired_msa) and (not has_paired_msa) and (not chain.templates):
              idx = seq_to_index.get(chain.sequence)
              if idx is None:
                # Should never happen, but keep the old behavior as fallback.
                processed_chains.append(self.process_protein_chain(chain))
                continue

              unpaired_msas = [
                  msa_by_seq_and_db["ur"][idx],
                  msa_by_seq_and_db["sm"][idx],
                  msa_by_seq_and_db["mg"][idx],
                  msa_by_seq_and_db["up"][idx],
                  merged_custom_msa_by_seq[idx],
              ]
              unpaired_protein_msa = msa.Msa.from_multiple_msas(
                  msas=unpaired_msas,
                  deduplicate=True,
              )
              unpaired_msa_a3m = unpaired_protein_msa.to_a3m()
              paired_msa_a3m = msa.Msa.from_empty(
                  query_sequence=chain.sequence,
                  chain_poly_type=mmcif_names.PROTEIN_CHAIN,
              ).to_a3m()

              template_hits = _get_protein_templates(
                  sequence=chain.sequence,
                  input_msa_a3m=unpaired_msa_a3m,
                  run_template_search=not has_templates,
                  templates_config=self._templates_config,
                  custom_templates_config=self._custom_templates_config,
                  pdb_database_path=self._pdb_database_path,
                  custom_template_cif_dir=self._custom_template_cif_dir,
              )
              templates = [
                  folding_input.Template(
                      mmcif=struc.to_mmcif(),
                      query_to_template_map=hit.query_to_hit_mapping,
                  )
                  for hit, struc in template_hits.get_hits_with_structures()
              ]

              processed_chains.append(
                  folding_input.ProteinChain(
                      id=chain.id,
                      sequence=chain.sequence,
                      ptms=chain.ptms,
                      unpaired_msa=unpaired_msa_a3m,
                      paired_msa=paired_msa_a3m,
                      templates=templates,
                  )
              )
            else:
              processed_chains.append(self.process_protein_chain(chain))
          case folding_input.RnaChain():
            processed_chains.append(self.process_rna_chain(chain))
          case _:
            processed_chains.append(chain)

      processed_fold_inputs.append(dataclasses.replace(fold_input, chains=processed_chains))

    return processed_fold_inputs
