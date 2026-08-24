/** First token after `>` is the allele name (IgSim / IMGT FASTA). */
export function parseFasta(text: string): Map<string, string> {
  const out = new Map<string, string>();
  let name = "";
  let chunks: string[] = [];
  const flush = () => {
    if (!name) return;
    out.set(name, chunks.join("").replace(/\s+/g, "").toUpperCase());
  };
  for (const line of text.split(/\r?\n/)) {
    if (line.startsWith(">")) {
      flush();
      name = line.slice(1).trim().split(/\s+/)[0] ?? "";
      chunks = [];
    } else {
      chunks.push(line);
    }
  }
  flush();
  return out;
}
