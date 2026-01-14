import pandas as pd
from concurrent.futures import ThreadPoolExecutor
import sys

def convert_csv_to_parquet(csv_file):
   try:
       df = pd.read_csv(csv_file)
       parquet_file = csv_file.replace('.csv', '.parquet')
       df.to_parquet(parquet_file)
       print(f"✓ {csv_file} → {parquet_file}")
       return True, csv_file
   except Exception as e:
       print(f"✗ {csv_file}: {str(e)}")
       return False, csv_file

# Get CSV files from command line arguments
csv_files = sys.argv[1:]

if not csv_files:
   print("Usage: python code.py file1.csv file2.csv file3.csv")
   sys.exit(1)

# Convert in parallel
with ThreadPoolExecutor(max_workers=4) as executor:
   results = list(executor.map(convert_csv_to_parquet, csv_files))

# Check results
failed_files = [file for success, file in results if not success]

if not failed_files:
   print("\n✅ All catalogs converted successfully!\n")
else:
   print(f"\n❌ Failed conversions:")
   for file in failed_files:
       print(f"   - {file}")