import os
import requests
import argparse
import sys
from concurrent.futures import ThreadPoolExecutor, as_completed

def download_assembly(pdb_id, output_dir):
	"""
	Downloads the first biological assembly for a given PDB ID.

	Args:
		pdb_id (str): The PDB ID (e.g., '1TIM').
		output_dir (str): The directory to save the downloaded file.

	Returns:
		str: A message indicating the result of the download attempt.
	"""
	pdb_id = pdb_id.lower().strip()
	if not pdb_id:
		return "Skipped empty line."

	# Construct the URL for the first biological assembly in mmCIF format
	url = f"https://files.rcsb.org/download/{pdb_id}-assembly1.cif.gz"
	
	# Define the output file path
	output_filename = f"{pdb_id}-assembly1.cif.gz"
	output_filepath = os.path.join(output_dir, output_filename)

	try:
		# Make the request to download the file
		response = requests.get(url, stream=True, timeout=30)

		# Check if the download was successful
		if response.status_code == 200:
			with open(output_filepath, 'wb') as f:
				for chunk in response.iter_content(chunk_size=8192):
					f.write(chunk)
			return f"Successfully downloaded: {output_filename}"
		else:
			# Handle cases where the assembly doesn't exist or ID is invalid
			return f"Failed to download for {pdb_id}. Status: {response.status_code} (URL: {url})"
	except requests.exceptions.RequestException as e:
		return f"Error downloading {pdb_id}. An error occurred: {e}"


def main():
	"""
	Main function to parse arguments and initiate downloads.
	"""
	parser = argparse.ArgumentParser(
		description="Download the first biological assembly for a list of PDB IDs.",
		formatter_class=argparse.RawTextHelpFormatter
	)
	parser.add_argument(
		"pdb_list_file",
		help="Path to a text file containing PDB IDs, one per line."
	)
	parser.add_argument(
		"output_dir",
		help="Path to the directory where the assembly files will be saved."
	)
	parser.add_argument(
		"-w", "--workers",
		type=int,
		default=1,
		help="Number of parallel download threads (default: 1)."
	)

	args = parser.parse_args()

	# --- Validate inputs ---
	if not os.path.isfile(args.pdb_list_file):
		print(f"Error: The file '{args.pdb_list_file}' was not found.")
		sys.exit(1)

	if not os.path.isdir(args.output_dir):
		print(f"The output directory '{args.output_dir}' does not exist. Creating it.")
		try:
			os.makedirs(args.output_dir)
		except OSError as e:
			print(f"Error: Could not create directory '{args.output_dir}'. {e}")
			sys.exit(1)

	# --- Read PDB IDs from file ---
	try:
		with open(args.pdb_list_file, 'r') as f:
			pdb_ids = [line.strip() for line in f if line.strip()]
	except IOError as e:
		print(f"Error reading PDB list file: {e}")
		sys.exit(1)
		
	if not pdb_ids:
		print("The PDB ID file is empty. Exiting.")
		sys.exit(0)

	print(f"Found {len(pdb_ids)} PDB IDs to download.")
	print(f"Saving files to: {args.output_dir}")
	print(f"Using {args.workers} parallel workers.")
	print("-" * 30)

	# --- Download files in parallel ---
	with ThreadPoolExecutor(max_workers=args.workers) as executor:
		# Submit all download tasks
		future_to_pdb = {executor.submit(download_assembly, pdb_id, args.output_dir): pdb_id for pdb_id in pdb_ids}
		
		# Process results as they complete
		for i, future in enumerate(as_completed(future_to_pdb), 1):
			result_message = future.result()
			# Print progress and result
			print(f"({i}/{len(pdb_ids)}) {result_message}")

	print("-" * 30)
	print("Download process finished.")


if __name__ == "__main__":
	main()
