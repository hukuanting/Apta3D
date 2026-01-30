import urllib.request
import json
import ssl
import time

def get_protein_family(uniprot_id):
    ctx = ssl.create_default_context()
    ctx.check_hostname = False
    ctx.verify_mode = ssl.CERT_NONE
    
    url = f"https://rest.uniprot.org/uniprotkb/{uniprot_id}"
    try:
        with urllib.request.urlopen(url, context=ctx) as response:
            data = json.loads(response.read().decode())
            
            # Extract family info
            families = []
            if 'comments' in data:
                for comment in data['comments']:
                    if comment['commentType'] == 'SIMILARITY':
                        for text in comment['texts']:
                            val = text['value']
                            if "Belongs to the" in val:
                                # Extract family name roughly
                                # "Belongs to the peptidase S1 family." -> "peptidase S1 family"
                                family = val.replace("Belongs to the ", "").replace(".", "")
                                families.append(family)
            
            # Extract Gene Name
            gene_name = None
            if 'genes' in data and len(data['genes']) > 0:
                if 'geneName' in data['genes'][0]:
                    gene_name = data['genes'][0]['geneName']['value']
                    
            organism_id = data['organism']['taxonId']
            
            return families, gene_name, organism_id
    except Exception as e:
        print(f"Error fetching {uniprot_id}: {e}")
        return [], None, None

def search_hard_negatives(family_name, organism_id, exclude_id):
    ctx = ssl.create_default_context()
    ctx.check_hostname = False
    ctx.verify_mode = ssl.CERT_NONE
    
    # Construct query
    # family:"peptidase S1 family" AND organism_id:9606 AND NOT accession:P00734
    query = f'family:"{family_name}" AND organism_id:{organism_id} AND NOT accession:{exclude_id} AND reviewed:true'
    encoded_query = urllib.parse.quote(query)
    url = f"https://rest.uniprot.org/uniprotkb/search?query={encoded_query}&size=5&format=json"
    
    print(f"Searching: {url}")
    
    try:
        with urllib.request.urlopen(url, context=ctx) as response:
            data = json.loads(response.read().decode())
            results = []
            for entry in data['results']:
                acc = entry['primaryAccession']
                name = entry['uniProtkbId']
                
                # Get protein name
                rec_name = "Unknown"
                if 'proteinDescription' in entry and 'recommendedName' in entry['proteinDescription']:
                     rec_name = entry['proteinDescription']['recommendedName']['fullName']['value']
                
                results.append((acc, name, rec_name))
            return results
    except Exception as e:
        print(f"Error searching negatives: {e}")
        return []

def main():
    target_id = "P00734" # Thrombin
    print(f"Analyzing {target_id}...")
    families, gene, org_id = get_protein_family(target_id)
    print(f"Family: {families}")
    print(f"Gene: {gene}")
    print(f"Organism: {org_id}")
    
    if families:
        # Use the last one as it's often the most specific or just try the first valid one
        fam = families[0]
        # Clean up family name for search if needed
        # Often it says "peptidase S1 family."
        print(f"Searching for hard negatives in family: {fam}")
        negatives = search_hard_negatives(fam, org_id, target_id)
        for neg in negatives:
            print(f"Found Negative: {neg}")

if __name__ == "__main__":
    main()
