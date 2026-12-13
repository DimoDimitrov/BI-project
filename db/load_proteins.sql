\set ON_ERROR_STOP on
\encoding UTF8

BEGIN;

DROP TABLE IF EXISTS proteins;

CREATE TABLE proteins (
    id                      integer PRIMARY KEY,
    accession               varchar(10) NOT NULL UNIQUE,
    entry_name              text NOT NULL,
    record_type             text NOT NULL,
    gene                    text NOT NULL,
    protein                 text NOT NULL,
    organism_latin          text NOT NULL,
    organism_common         text NOT NULL,
    taxon_id                integer NOT NULL,
    phylum                  text NOT NULL,
    class                   text NOT NULL,
    "order"                 text NOT NULL,  -- quoted: ORDER is a reserved word in SQL
    family                  text NOT NULL,
    genus                   text NOT NULL,
    taxon_group             text NOT NULL,
    length                  integer NOT NULL,
    mass_da                 integer NOT NULL,
    protein_existence       text NOT NULL,
    annotation_score        numeric(2,1) NOT NULL,
    is_fragment             text NOT NULL CHECK (is_fragment IN ('да', 'не')),
    chain                   text NOT NULL,
    initiator_met           text NOT NULL,
    protein_family          text NOT NULL,
    function                text NOT NULL,
    subunit                 text NOT NULL,
    tissue                  text NOT NULL,
    keywords                text NOT NULL,
    binding_sites           text NOT NULL,
    modified_residues       text NOT NULL,
    pfam                    text NOT NULL,
    interpro                text NOT NULL,
    prosite                 text NOT NULL,
    pdb_structures_count    integer NOT NULL,
    pdb_ids_first5          text NOT NULL,
    pubmed_count            integer NOT NULL,
    natural_variants_count  integer NOT NULL,
    disease                 text NOT NULL,
    disease_class           text NOT NULL,
    include_in_study        text NOT NULL CHECK (include_in_study IN ('да', 'не')),
    exclude_reason          text NOT NULL,
    uniprot_entry_version   integer NOT NULL,
    sequence_version        integer NOT NULL,
    date_created            date NOT NULL,
    date_modified           date NOT NULL,
    source                  text NOT NULL,
    url                     text NOT NULL,
    sequence                text NOT NULL CHECK (sequence ~ '^[ACDEFGHIKLMNPQRSTVWYBZX]+$'),
    CHECK (length = char_length(sequence))
);

\copy proteins FROM 'information/hemoglobin_proteins.csv' WITH (FORMAT csv, HEADER true)

COMMIT;

SELECT count(*) AS rows_loaded FROM proteins;
