#!/usr/bin/env python3

#create Factory that contains all databases, so they can be queried without caring about their implementations

#How about just an object that has e.g. a dict for those
from typing import List, Dict, Any, Optional, Sequence
from data_access.db import ExtDB
from data_access import custom_catalog, gwcatalog_api, alleledb
from autoreporting_utils import *

#TODO: change into ExtDB because it kinda already is
class CompoundDB(ExtDB):
    def __init__(self, conf: Sequence[ExtDB]):
        self.db=[]
        for db in conf:
            self.db.append(db)
        self.__get_trait=None
        self.__get_associations=None

    def associations_for_regions(self, regions: List[Region] ) -> List[Dict[str, Any]]:
        #for every database, query the regions and append the results
        results = []
        for db in self.db:
            results.extend( db.associations_for_regions( regions ) )
        return results

def db_factory(use_gwascatalog:bool, custom_dataresource, localdb_path, gwas_width, gwas_pval, allele_filepath) -> ExtDB:
    """Build the comparison database.
    GWAS Catalog associations are read only from a local copy of the catalog
    (--local-gwascatalog). The GWAS Catalog v1 REST APIs used by the former
    'gwas' and 'summary_stats' choices were retired by EBI in August 2026.
    """
    gwapi:Optional[ExtDB]=None
    customresource=None
    if use_gwascatalog:
        if not localdb_path:
            raise ValueError("GWAS Catalog comparison requires a local GWAS Catalog file: supply --local-gwascatalog")
        allele_database = alleledb.VCFAlleleDB(allele_filepath)
        gwapi=gwcatalog_api.LocalDB(localdb_path,gwas_pval,gwas_width,allele_database)
    if custom_dataresource != "":
        customresource = custom_catalog.CustomCatalog(custom_dataresource,gwas_pval,gwas_width)
    dataresources:Sequence[ExtDB] = [a for a in [gwapi, customresource] if a is not None]
    datadb = CompoundDB(dataresources)
    return datadb