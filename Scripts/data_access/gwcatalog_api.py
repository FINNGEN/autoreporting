import json, requests
import time
import abc
import os
from typing import List, Text, Dict, Any, Optional, NamedTuple
from io import StringIO
from itertools import groupby
from collections import defaultdict
import pandas as pd, numpy as np # type: ignore
from data_access.db import ExtDB, AlleleDB, Location, VariantData, Variant, Rsid, RsidVar
from autoreporting_utils import Region
from multiprocessing.dummy import Pool as ThreadPool

class RequestError(Exception):
    """
    Unrecoverable error baseclass for try_request errors
    """
    pass

class ResourceNotFound(RequestError):
    """
    Value does not exist in database or it was not found for some other reason
    """
    def __init__(self,parameters=None):
        super(RequestError,self).__init__()
        self.parameters=parameters
    pass

class ResponseFailure(RequestError):
    """
    The request aborted due to some error
    """
    def __init__(self,parameters=None):
        super(RequestError,self).__init__()
        self.parameters=parameters

# GWAS Catalog chromosome -> chromosome in our data. Same mapping as in VCFAlleleDB.
GWCAT_CHROMOSOMES = {"X":"23","Y":"24","MT":"25"}

class SummaryApi(ExtDB):
    """ 
    Gwas Catalog summary statistic API
    """
    def __init__(self, pval_threshold, padding, threads):
        self.__get_trait=get_trait_name
        self.pval_threshold = float(pval_threshold)
        self.pad = int(padding)
        self.threads = threads
        self.result_size=100

    def __get_associations(self,chromosome,start,end):
        pval=self.pval_threshold
        start=max(0,int(start)-self.pad)
        end=int(end)+self.pad
        size=self.result_size
        p_lower=1e-323
        base_url="https://www.ebi.ac.uk/gwas/summary-statistics/api/chromosomes/"
        association="/associations"
        url="{}{}{}".format(base_url,chromosome,association)
        payload={"p_upper":pval,"p_lower":p_lower,
            "reveal":"all","bp_lower":start,"bp_upper":end,"start":0,"size":size}
        try:
            r=try_request("GET",url,params=payload)
        except ResourceNotFound:
            print("No variants found in {}:{}-{}".format(chromosome,start,end))
            return []
        except ResponseFailure:
            print("Request failure for {}:{}-{}".format(chromosome,start,end))
            return []
        dump=r.json()
        dumplst=[]
        if "_links" not in dump.keys():
            return []
        dumplst.append(dump["_embedded"]["associations"])
        i=1
        while "next" in dump["_links"].keys():
            try:
                r=try_request("GET",url,params=payload)
            except ResourceNotFound:
                print("No variants found in {}:{}-{}".format(chromosome,start,end))
                return []
            except ResponseFailure:
                print("Request failure for {}:{}-{}".format(chromosome,start,end))
                return []
            if type(r) == type(None):
                break
            dump=r.json()
            dumplst.append(dump["_embedded"]["associations"])
            if "_links" not in dump.keys():
                break
            i+=1
        retval_=parse_output(dumplst)
        retval=[]
        for record in retval_:
            if record["hm_code"] not in [9, 14, 15, 16, 17, 18]:
                retval.append({"chrom":record["chromosome"],"pos":record["base_pair_location"],"ref":record["hm_effect_allele"],
                "alt":record["hm_other_allele"],"pval":record["p_value"],"trait":record["trait"][0]})
        for record in retval:
            record["trait_name"] = self.__get_trait(record["trait"])
        return retval

    def associations_for_regions(self, regions: List[Region]) -> List[Dict[str, Any]]:
        """Return associations for a list of Regions
        Args:
            regions (List[Region]): The list of regions for which associations are queried
        """
        data_lst=[]
        for region in regions:
            data_lst.append([region.chrom,region.start,region.end])
        results = None
        with ThreadPool(self.threads) as pool:
            results=pool.starmap(self.__get_associations,data_lst)
        results=[r for r in results if r != None]
        results=[i for sublist in results for i in sublist]
        return results


def _gwcat_set_column_types(data: pd.DataFrame) -> pd.DataFrame:
    """Helper funtion to set the types of dataframe columns.
    Column types: {chrom:str, pos:int, pval:float, trait:str}
    Args:
        data (pd.DataFrame): Dataframe with gwcatalog asssociations
    Returns:
        (pd.DataFrame): The same dataframe with columns set correctly
    """
    rename={"CHR_ID":"chrom","CHR_POS":"pos","P-VALUE":"pval","PVALUE_MLOG":"pval_mlog","MAPPED_TRAIT":"trait_name","STUDY":"study","LINK":"study_link","SNP_ID_CURRENT":"rsid"}
    data=data.rename(columns=rename)
    data=data.astype(dtype={"chrom":str,"pval":float,"trait":str})
    data["pos"] = pd.to_numeric(data["pos"],errors="coerce")
    data = data.dropna(subset={"pos"})
    data=data.astype(dtype={"pos":int}) 
    retcols=["chrom","pos","rsid","pval","pval_mlog","trait","trait_name","study","study_link"]
    return data.loc[:,retcols]

class LocalDB(ExtDB):

    def __init__(self, db_path: str, pval_threshold: float, padding: int, alleledb: AlleleDB):
        self.pad = int(padding)
        self.pval_threshold = float(pval_threshold)
        try:
            self.df=pd.read_csv(db_path,sep="\t",low_memory=False)
        except FileNotFoundError as err:
            raise FileNotFoundError("argument {} to flag '--local-gwascatalog' not found: Does the file exist?".format(db_path))
        self.alleledb = alleledb
        self.df=self.df.astype(str)
        # GWAS Catalog uses X, Y and MT. Use the same numeric chromosomes as the summary statistics and the allele VCF (VCFAlleleDB).
        self.df["CHR_ID"]=self.df["CHR_ID"].replace(GWCAT_CHROMOSOMES)
        # trait names for each trait URI, used to split MAPPED_TRAIT of multi-trait rows (see split_trait_names)
        self.trait_names=trait_names_by_uri(self.df)
        self.df=self.df.loc[ ~ self.df["CHR_POS"].str.contains(";") ,:]
        self.df=self.df.loc[ ~ self.df["CHR_POS"].str.contains("x") ,:]
        self.df["CHR_POS"]=pd.to_numeric(self.df["CHR_POS"],errors="coerce")
        self.df["SNP_ID_CURRENT"]=pd.to_numeric(self.df["SNP_ID_CURRENT"],errors="coerce")
        self.df["P-VALUE"]=pd.to_numeric(self.df["P-VALUE"],errors="coerce")
        self.df["PVALUE_MLOG"]=pd.to_numeric(self.df["PVALUE_MLOG"],errors="coerce")
        self.df=self.df.dropna(axis="index",subset=["CHR_POS","CHR_ID","P-VALUE","PVALUE_MLOG","SNP_ID_CURRENT"])
        self.df=self.df.astype({"CHR_POS":int,"P-VALUE":float,"SNP_ID_CURRENT": int})
        self.df=self.df.loc[self.df["P-VALUE"]<=self.pval_threshold ,:] #filter the df now by pval
    
    def __get_associations(self, chromosome: str, start: int, end: int)-> List[Dict[str,Any]]:
        start=max(0,int(start)-self.pad)
        end=int(end)+self.pad
        #filter based on chromosome, start, end, pval
        df=self.df.loc[self.df["CHR_ID"]==str(chromosome),:].copy()
        df=df.loc[ (df["CHR_POS"] >=start)& (df["CHR_POS"] <=end ) ,:]
        if df.empty:
            return []
        cols=["SNP_ID_CURRENT","CHR_ID","CHR_POS","P-VALUE","PVALUE_MLOG","MAPPED_TRAIT","MAPPED_TRAIT_URI","LINK","STUDY"]
        tmpdf=df.loc[:,cols].copy()
        #deal with multiple efo codes in retval trait uri column
        retval = split_traits(tmpdf,known_names=self.trait_names)
        if retval.empty:
            return []
        retval=retval.reset_index()
        retval.loc[:,"trait"]=retval.loc[:,"MAPPED_TRAIT_URI"].apply(lambda x: parse_efo(x))
        retval=_gwcat_set_column_types(retval)
        return retval.to_dict("records")

    def associations_for_regions(self, regions: List[Region]) -> List[Dict[str, Any]]:
        """Get associations for a list of Regions
        Args:
            regions(List[Region]): A list of Regions
        Returns:
        List[Dict[str, Any]]: A List of associations for variants in the regions
        """
        out= []
        for region in regions:
            try:
                out.extend(self.__get_associations(region.chrom,region.start,region.end))
            except:
                pass
        #TODO: get rid of this ugly format switching
        result_df = pd.DataFrame(out)
        if result_df.empty:
            return []
        df_out = add_alleles(result_df,self.alleledb)
        return df_out.to_dict("records")

def add_alleles(gwasdata: pd.DataFrame, alleledb : AlleleDB):
    """Add allele data for variants
    Args:
        gwasdata (pd.DataFrame): Input dataframe with at least columns (chrom, pos, rsid)
        alleledb (AlleleDB): Allele DAO
    Returns:
        (pd.DataFrame): Dataframe with added columns (ref, alt)
    """
    #get the Locations
    data = gwasdata[["chrom","pos"]].drop_duplicates()
    locs = []
    for t in data[["chrom","pos"]].itertuples():
        locs.append(Location(t.chrom,int(t.pos)))
    #get allele lst
    variantlst = alleledb.get_alleles(locs)
    variantlst = [a for a in variantlst if a.biallelic()]
    gwas_rsid_list = [Rsid(Location(a.chrom,a.pos),a.rsid) for a in gwasdata.itertuples()]
    variants_with_alleles = _resolve_alleles(gwas_rsid_list,variantlst)
    flat_vars = [
        (
            a.variant.chrom,
            a.variant.pos,
            a.variant.ref,
            a.variant.alt,
            a.rsid
        )
        for a in variants_with_alleles
    ]
    variant_df = pd.DataFrame(flat_vars,columns=["chrom","pos","ref","alt","rsid"])
    out = gwasdata.merge(variant_df,how="inner",on=["chrom","pos","rsid"]).drop_duplicates(keep="first")
    return out

def _resolve_alleles(rsids: List[Rsid], variantdata: List[VariantData])->List[RsidVar]:
    """Resolve alleles from a list of VariantData and a pd.dataframe
    Args:
        rsids (List[Rsid]): List of Rsid objects
        variantdata (List[VariantData]): List of VariantData objects
    Returns:
        (List[RsidVar]): List of RsidVar objects (Namedtuple with fields variant:Variant,rsid:str)
    """
    #form dataframe
    _vardf = [(a.variant.chrom, a.variant.pos, a.variant.ref, ','.join([a.variant.alt]+a.other_alts), a.rsid) for a in variantdata]
    vardf = pd.DataFrame(_vardf,columns=["chrom","pos","ref","alt","rsid"])
    df = pd.DataFrame([(a.location.chromosome,a.location.position, a.rsid) for a in rsids ],columns=["chrom","pos","rsid"]).drop_duplicates()
    vardf = vardf.drop_duplicates()
    #ensure both have same types
    vardf = vardf.astype({"pos":int,"rsid":int})
    df = df.astype({"pos":int,"rsid":int})
    merged_data = df.merge(vardf, how="inner",on=["chrom","pos","rsid"])
    return [
        RsidVar(
            Variant(
                a.chrom,
                a.pos,
                a.ref,
                a.alt
            ),
            a.rsid
        ) 
        for a in merged_data.itertuples()
    ]

class GwasApi(ExtDB):
    """ 
    Gwas Catalog + ensembl api, returning values identical to the gwas catalog website.
    """

    def __init__(self, pval_threshold, padding, threads, alleledb):
        self.pval_threshold = float(pval_threshold)
        self.pad = int(padding)
        self.threads = threads
        self.alleledb=alleledb

    def __get_associations(self,chromosome,start,end):
        pval=self.pval_threshold
        start=max(0,int(start)-self.pad)
        end=int(end)+self.pad
        url="https://www.ebi.ac.uk/gwas/api/search/downloads?q=chromosomeName: {} AND chromosomePosition:[ {} TO {}"\
            "]&pvalfilter=&orfilter=&betafilter=&datefilter=&genomicfilter=&genotypingfilter[]=&traitfilter[]=&dateaddedfilter=&facet=association&efo=true".format(
            chromosome,start,end)
        #gwcat_response=requests.get(url)
        try:
            gwcat_response=try_request("GET",url=url)
        except ResourceNotFound:
            return []
        except ResponseFailure as e:
            print(e,e.parameters)
            return []
        s_io=StringIO(gwcat_response.text)
        df=pd.read_csv(s_io,sep="\t")
        if df.empty:
            return []
        cols=["SNP_ID_CURRENT","CHR_ID","CHR_POS","P-VALUE","PVALUE_MLOG","MAPPED_TRAIT","MAPPED_TRAIT_URI","LINK","STUDY"]
        tmpdf=df.loc[:,cols].copy()
        #deal with multiple efo codes in retval trait uri column
        retval = split_traits(tmpdf)
        if retval.empty:
            return []
        retval=retval.reset_index()
        retval.loc[:,"trait"]=retval.loc[:,"MAPPED_TRAIT_URI"].apply(lambda x: parse_efo(x))
        retval=_gwcat_set_column_types(retval)
        retval = retval[retval["pval"]<=pval]
        return retval.to_dict("records")

    def associations_for_regions(self, regions: List[Region]) -> List[Dict[str, Any]]:
        data_lst=[]
        for region in regions:
            data_lst.append([region.chrom,region.start,region.end])
        results = None
        with ThreadPool(self.threads) as pool:
            results=pool.starmap(self.__get_associations,data_lst)
        results=[r for r in results if r != None]
        results=[i for sublist in results for i in sublist]
        #TODO: get rid of this ugly format switching
        result_df = pd.DataFrame(results)
        if result_df.empty:
            return []
        df_out = add_alleles(result_df,self.alleledb)
        return df_out.to_dict("records")

def parse_output(dumplst):
    rows=[]
    for d in dumplst:
        for k in d.keys():
            rows.append(d[k])
    return rows

def get_trait_name(trait):
    base_url="https://www.ebi.ac.uk/gwas/rest/api/efoTraits/"
    try:
        r=try_request("GET",url="{}{}".format(base_url,trait) )
    except ResourceNotFound:
        print("Trait {} not found in GWASCatalog".format(trait))
        return "NA"
    except ResponseFailure:
        print("Request for trait {} failed".format(trait))
        return "NA"
    except:#unhandled exceptions
        raise
    else:
        return r.json()["trait"]

def try_request(method,url,headers="",data="", params={},retry_count=5):
    """
    Make a GET/POST request and handle possible errors
    In: method, url, headers,data,parameters, number fo times to retry the request
    Out: Request or None
    """
    try:
        r=requests.request(method=method, url=url, headers=headers,params=params,data=data)
        tries=2
        while r.status_code not in (200,400,404):
            time.sleep(0.5)
            r=requests.request(method=method, url=url, headers=headers,params=params,data=data)
            if tries >= retry_count:
                print("{} Request {} with parameters {}; headers {}; data {}; returned code {} with attempt {}".format(method,
                    url,
                    params,
                    headers,
                    data,
                    r.status_code
                    ,tries+1))
                break
            tries+=1
    except Exception as e:
        print("Request caused an exception:{}".format(e))
        raise ResponseFailure(parameters=e)
    if r.status_code in (400,404):
        raise ResourceNotFound(parameters={"url":r.url,"params":params,"headers":headers,"data":data,"status_code":r.status_code})
    if r.status_code not in (200,):
        raise ResponseFailure(parameters={"url":r.url,"params":params,"headers":headers,"data":data,"status_code":r.status_code})
    return r

def parse_efo(code):
    if type(code) != type("string"):
        print("Invalid EFO code:{}".format(code) )
        return "NAN"
    else: 
        return code.split("/").pop()


def _segment_trait_names(tokens: List[str], uris: List[str], known_names: Dict[str,str]) -> List[List[str]]:
    """Ways to join consecutive tokens with ', ' into one name per URI, so that URIs with a known name get exactly that name.
    Args:
        tokens (List[str]): MAPPED_TRAIT split on ', '
        uris (List[str]): MAPPED_TRAIT_URI split on ','
        known_names (Dict[str,str]): URI -> trait name
    Returns:
        (List[List[str]]): At most two solutions, so one solution means that the split is unambiguous.
    """
    solutions: List[List[str]] = []
    def walk(i: int, j: int, names: List[str]) -> None:
        if len(solutions) > 1:
            return
        if j == len(uris):
            if i == len(tokens):
                solutions.append(names)
            return
        known = known_names.get(uris[j])
        max_len = len(tokens) - i - (len(uris) - j - 1)
        lengths = [known.count(", ") + 1] if known is not None else range(1, max_len + 1)
        for k in lengths:
            if k < 1 or k > max_len:
                continue
            name = ", ".join(tokens[i:i+k])
            if known is not None and name != known:
                continue
            walk(i + k, j + 1, names + [name])
    walk(0, 0, [])
    return solutions

def split_trait_names(names: str, uris: List[str], known_names: Optional[Dict[str,str]] = None) -> List[str]:
    """Split a MAPPED_TRAIT value into one trait name per MAPPED_TRAIT_URI.
    The names are separated by ', ' and are in the same order as the URIs, but a name can also contain ', ',
    e.g. 'osteoarthritis, hip', or ',', e.g. 'N6,N6-dimethyllysine measurement'.
    Args:
        names (str): MAPPED_TRAIT value
        uris (List[str]): MAPPED_TRAIT_URI split on ','
        known_names (Optional[Dict[str,str]]): URI -> trait name, used to resolve names that contain ', ' (see trait_names_by_uri)
    Returns:
        (List[str]): One name per URI. If the names can not be split unambiguously, each URI gets the whole MAPPED_TRAIT value.
    """
    n = len(uris)
    if type(names) != str:
        return [names]*n
    tokens = [t.strip() for t in names.split(", ")]
    if len(tokens) == n:
        return tokens
    if len(tokens) > n:
        solutions = _segment_trait_names(tokens, uris, known_names or {})
        if len(solutions) == 1:
            return solutions[0]
    # names separated by ',' without a space
    tokens = [t.strip() for t in names.split(",")]
    if len(tokens) == n:
        return tokens
    return [names.strip()]*n

def trait_names_by_uri(df: pd.DataFrame, traitname: str = "MAPPED_TRAIT", traituriname: str = "MAPPED_TRAIT_URI") -> Dict[str,str]:
    """Trait name for each trait URI, from the rows where it is unambiguous:
    rows with one URI, and rows with as many ', '-separated names as URIs. URIs with conflicting names are left out.
    Args:
        df (pd.DataFrame): GWAS Catalog associations
    Returns:
        (Dict[str,str]): URI -> trait name
    """
    names: Dict[str,set] = defaultdict(set)
    for trait, uri in df[[traitname, traituriname]].drop_duplicates().itertuples(index=False):
        if type(trait) != str or type(uri) != str:
            continue
        uris = [u.strip() for u in uri.split(",")]
        tokens = [t.strip() for t in trait.split(", ")] if len(uris) > 1 else [trait.strip()]
        if len(tokens) == len(uris):
            for u, t in zip(uris, tokens):
                names[u].add(t)
    return {u: next(iter(n)) for u, n in names.items() if len(n) == 1}

def split_traits(df,traitname="MAPPED_TRAIT",traituriname="MAPPED_TRAIT_URI",known_names: Optional[Dict[str,str]]=None):
    """
    Split gwascatalog trait column to single traits.
    Does this by duplicating rows with multiple traits to multiple rows, each containing only one trait.
    In: Dataframe containing information and the trait columns, 'MAPPED_TRAIT' and 'MAPPED_TRAIT_URI',
        optional URI -> trait name mapping to split trait names that contain commas (see split_trait_names)
    Out: Same dataframe with the information and columns 'MAPPED_TRAIT' and 'MAPPED_TRAIT_URI'
    """
    retval=[]
    if (traitname not in df.columns) or (traituriname not in df.columns) :
        return None
    for row in df.itertuples(index=False):
        if type(getattr(row,traituriname)) == type("string"):
            if "," in getattr(row,traituriname):
                efos=getattr(row,traituriname).split(",")
                efos=[e.strip() for e in efos]
                traits=split_trait_names(getattr(row,traitname),efos,known_names)
                for idx, (efo,trait) in enumerate(zip(efos,traits)):
                    new_row=row._replace(**{traitname:trait, traituriname:efo})
                    retval.append(new_row)
            else:
                retval.append(row)
        else:
            retval.append(row)
    retval=pd.DataFrame.from_records(retval,columns=df.columns)
    return retval
