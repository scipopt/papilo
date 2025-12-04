import re
import sys

def parse_clique_probing(filename):
    total_propagations = 0
    total_duplicate_vars = 0
    total_individual_vars = 0
    
    pattern = r'Clique Probing on \d+ Cliques with (\d+) propagations on (\d+) duplicate variables and (\d+) individual variables'
    pattern2 = r'Normal probing on (\d+) variables'
    
    try:
        with open(filename, 'r') as f:
            for line in f:
                match = re.search(pattern, line)
                if match:
                    propagations = int(match.group(1))
                    duplicate_vars = int(match.group(2))
                    individual_vars = int(match.group(3))
                    
                    total_propagations += propagations
                    total_duplicate_vars += duplicate_vars
                    total_individual_vars += individual_vars
                match2 = re.search(pattern2, line)
                if match2:
                    propagations = 2*int(match2.group(1))
                    duplicate_vars = int(match2.group(1))
                    individual_vars = int(match2.group(1))
                    total_propagations += propagations
                    total_duplicate_vars += duplicate_vars
                    total_individual_vars += individual_vars
        
        return total_propagations, total_duplicate_vars, total_individual_vars
    
    except FileNotFoundError:
        print(f"Error: File '{filename}' not found")
        return 0, 0, 0
    except Exception as e:
        print(f"Error reading '{filename}': {e}")
        return 0, 0, 0

def main():
    files = [r"check.miplib2017_benchmark.scip.M640.cliqueab.out",
    r"check.miplib2017_benchmark.scip.M640.cliqueab-s1.out",
    r"check.miplib2017_benchmark.scip.M640.cliqueab-s2.out",
    r"check.miplib2017_benchmark.scip.M640.cliqueab-s3.out"]
    
    if len(sys.argv) > 1:
        files = sys.argv[1:]
    
    grand_total_propagations = 0
    grand_total_duplicate_vars = 0
    grand_total_individual_vars = 0
    
    print("Parsing clique probing statistics from log files...\n")
    
    for filename in files:
        props, dup_vars, ind_vars = parse_clique_probing(filename)
        print(f"{filename}:")
        print(f"  Propagations: {props}")
        print(f"  Duplicate variables: {dup_vars}")
        print(f"  Individual variables: {ind_vars}")
        print()
        
        grand_total_propagations += props
        grand_total_duplicate_vars += dup_vars
        grand_total_individual_vars += ind_vars
    
    print("=" * 50)
    print("GRAND TOTALS across all clique probing files:")
    print(f"  Total propagations: {grand_total_propagations}")
    print(f"  Total duplicate variables: {grand_total_duplicate_vars}")
    print(f"  Total individual variables: {grand_total_individual_vars}")

    files = [r"check.miplib2017_benchmark.scip.M640.default.out",
    r"check.miplib2017_benchmark.scip.M640.default-s1.out",
    r"check.miplib2017_benchmark.scip.M640.default-s2.out",
    r"check.miplib2017_benchmark.scip.M640.default-s3.out"]
    
    if len(sys.argv) > 1:
        files = sys.argv[1:]
    
    grand_total_propagations = 0
    grand_total_duplicate_vars = 0
    grand_total_individual_vars = 0
    
    print("Parsing clique probing statistics from log files...\n")
    
    for filename in files:
        props, dup_vars, ind_vars = parse_clique_probing(filename)
        print(f"{filename}:")
        print(f"  Propagations: {props}")
        print(f"  Duplicate variables: {dup_vars}")
        print(f"  Individual variables: {ind_vars}")
        print()
        
        grand_total_propagations += props
        grand_total_duplicate_vars += dup_vars
        grand_total_individual_vars += ind_vars
    
    print("=" * 50)
    print("GRAND TOTALS across all default files:")
    print(f"  Total propagations: {grand_total_propagations}")
    print(f"  Total duplicate variables: {grand_total_duplicate_vars}")
    print(f"  Total individual variables: {grand_total_individual_vars}")


if __name__ == "__main__":
    main()