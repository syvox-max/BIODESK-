# BioDesk

One screen for DNA and RNA read quality control and trimming, plus bacterial genome assembly, inside WSL.
BioDesk is a simple web interface. The real tools (FastQC, fastp, Trimmomatic, Unicycler) run in the background.

![BioDesk screen](screenshot.png)

## What it does

| Step | Tool | DNA | RNA |
|---|---|---|---|
| Quality check | FastQC | Yes | Yes |
| Trimming | fastp or Trimmomatic | Yes | Yes |
| Assembly | Unicycler | Bacterial genomes only | No |

It opens `.gz`, `.fastq`, `.fq`, `.fasta`, `.fa` and `.fna` files.
It does not do RNA-seq alignment or gene counting.

## Installation (Windows with WSL)

1. Open PowerShell as administrator, run `wsl --install`, and restart the computer.
2. Open Ubuntu and create your user name and password.
3. In Ubuntu, copy and paste these commands:

```bash
sudo apt update && sudo apt install -y git wget
git clone https://github.com/syvox-max/BIODESK-.git
cd BIODESK-
bash install.sh
```

The installation is needed only once. It requires internet and may take some time.

## Start

```bash
cd ~/BIODESK-
bash start.sh
```

Open http://localhost:8765 in your browser. Keep the Ubuntu window open. Press Ctrl+C to close.

## Use

1. Click a file to open it.
2. Click **Use open file as Read 1** (and Read 2 for paired-end data).
3. Run FastQC.
4. Run fastp or Trimmomatic.
5. For bacterial DNA, choose the `clean_R1` and `clean_R2` files and run Unicycler.

Results are saved in `~/biodesk_results`.

## Problems

- A tool shows a cross at the top: start BioDesk with `bash start.sh`.
- The assembly stops: real data may need more memory than your computer has.
- Trimmomatic assumes Phred+33 quality scores.

## Testing

The four tools were run through BioDesk on small simulated data on Linux. It has not yet been tested on every WSL setup.

## Credits

Please cite the original tools in your research:
[FastQC](https://github.com/s-andrews/FastQC), [fastp](https://github.com/OpenGene/fastp),
[Trimmomatic](https://github.com/usadellab/Trimmomatic), [Unicycler](https://github.com/rrwick/Unicycler).
