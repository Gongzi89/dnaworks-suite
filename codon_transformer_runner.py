"""
DNAWorks Enhanced — CodonTransformer Integration
=================================================
将 CodonTransformer (Transformer-based, 164物种, ~1M训练基因对)
集成进 DNAWorks Python 重写版的后端脚本。

安装依赖:
    pip install CodonTransformer torch transformers

用法:
    python codon_transformer_runner.py --protein "MKTAYIAK..." --organism "Homo sapiens"
    python codon_transformer_runner.py --protein "MKTAYIAK..." --organism "Escherichia coli general" --stochastic --temperature 0.5
    python codon_transformer_runner.py --list-organisms
"""

import argparse
import json
import sys

# ── 支持的宿主生物（CodonTransformer fine-tuned 的15个物种） ──────────────────
SUPPORTED_ORGANISMS = [
    "Homo sapiens",
    "Mus musculus",
    "Escherichia coli general",
    "Saccharomyces cerevisiae",
    "Arabidopsis thaliana",
    "Danio rerio",
    "Drosophila melanogaster",
    "Caenorhabditis elegans",
    "Bacillus subtilis",
    "Pichia pastoris",
    "Chinese hamster ovary (CHO)",
    "Nicotiana tabacum",
    "Zea mays",
    "Oryza sativa",
    "Chloroplast universal",
]

# ── 验证蛋白质序列 ────────────────────────────────────────────────────────────
VALID_AA = set("ACDEFGHIKLMNPQRSTVWY*")

def validate_protein(seq: str) -> str:
    seq = seq.strip().upper().replace(" ", "").replace("\n", "")
    invalid = set(seq) - VALID_AA
    if invalid:
        raise ValueError(f"无效氨基酸字符: {invalid}")
    if len(seq) < 10:
        raise ValueError("蛋白质序列过短（最少10个氨基酸）")
    if len(seq) > 2048:
        raise ValueError("序列过长（CodonTransformer 最大支持 2048 tokens）")
    return seq


# ── 经典密码子优化（回退方案，无需模型） ─────────────────────────────────────
CODON_TABLE = {
    'F':['TTT','TTC'],'L':['TTA','TTG','CTT','CTC','CTA','CTG'],
    'I':['ATT','ATC','ATA'],'M':['ATG'],'V':['GTT','GTC','GTA','GTG'],
    'S':['TCT','TCC','TCA','TCG','AGT','AGC'],'P':['CCT','CCC','CCA','CCG'],
    'T':['ACT','ACC','ACA','ACG'],'A':['GCT','GCC','GCA','GCG'],
    'Y':['TAT','TAC'],'H':['CAT','CAC'],'Q':['CAA','CAG'],
    'N':['AAT','AAC'],'K':['AAA','AAG'],'D':['GAT','GAC'],
    'E':['GAA','GAG'],'C':['TGT','TGC'],'W':['TGG'],
    'R':['CGT','CGC','CGA','CGG','AGA','AGG'],'G':['GGT','GGC','GGA','GGG'],
    '*':['TAA','TAG','TGA'],
}
CODON_FREQ_HUMAN = {
    'TTT':0.46,'TTC':0.54,'TTA':0.08,'TTG':0.13,'CTT':0.13,'CTC':0.20,'CTA':0.07,'CTG':0.40,
    'ATT':0.36,'ATC':0.47,'ATA':0.17,'ATG':1.00,'GTT':0.18,'GTC':0.24,'GTA':0.12,'GTG':0.46,
    'TCT':0.15,'TCC':0.22,'TCA':0.15,'TCG':0.06,'AGT':0.15,'AGC':0.24,
    'CCT':0.29,'CCC':0.32,'CCA':0.28,'CCG':0.11,'ACT':0.25,'ACC':0.36,'ACA':0.28,'ACG':0.11,
    'GCT':0.27,'GCC':0.40,'GCA':0.23,'GCG':0.11,'TAT':0.44,'TAC':0.56,
    'CAT':0.42,'CAC':0.58,'CAA':0.27,'CAG':0.73,'AAT':0.47,'AAC':0.53,
    'AAA':0.43,'AAG':0.57,'GAT':0.46,'GAC':0.54,'GAA':0.42,'GAG':0.58,
    'TGT':0.46,'TGC':0.54,'TGG':1.00,'CGT':0.08,'CGC':0.19,'CGA':0.11,
    'CGG':0.20,'AGA':0.21,'AGG':0.21,'GGT':0.16,'GGC':0.34,'GGA':0.25,'GGG':0.25,
}

def classic_optimize(protein: str) -> str:
    result = []
    for aa in protein:
        codons = CODON_TABLE.get(aa, [])
        if not codons:
            result.append("NNN")
            continue
        best = max(codons, key=lambda c: CODON_FREQ_HUMAN.get(c, 0))
        result.append(best)
    return "".join(result)


# ── CodonTransformer 推理 ─────────────────────────────────────────────────────
def run_codon_transformer(
    protein: str,
    organism: str = "Homo sapiens",
    deterministic: bool = True,
    temperature: float = 0.2,
    top_p: float = 0.95,
) -> dict:
    """
    调用 CodonTransformer 预训练模型进行密码子优化。
    首次运行会从 HuggingFace 下载模型（约 360MB）。
    """
    try:
        import torch
        from transformers import AutoTokenizer, BigBirdForMaskedLM
        from CodonTransformer.CodonPrediction import predict_dna_sequence
        from CodonTransformer.CodonJupyter import format_model_output
    except ImportError as e:
        raise ImportError(
            f"缺少依赖: {e}\n"
            "请运行: pip install CodonTransformer torch transformers"
        )

    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    print(f"[INFO] 使用设备: {device}", file=sys.stderr)
    print(f"[INFO] 加载模型 adibvafa/CodonTransformer ...", file=sys.stderr)

    tokenizer = AutoTokenizer.from_pretrained("adibvafa/CodonTransformer")
    model = BigBirdForMaskedLM.from_pretrained("adibvafa/CodonTransformer").to(device)

    print(f"[INFO] 模型加载完成，开始优化...", file=sys.stderr)

    output = predict_dna_sequence(
        protein=protein,
        organism=organism,
        device=device,
        tokenizer=tokenizer,
        model=model,
        attention_type="original_full",   # 短序列用 original_full 更准确
        deterministic=deterministic,
        temperature=temperature,
        top_p=top_p,
    )

    formatted = format_model_output(output)

    return {
        "method": "CodonTransformer",
        "organism": organism,
        "deterministic": deterministic,
        "temperature": temperature if not deterministic else None,
        "dna_sequence": output.predicted_dna,
        "protein_input": protein,
        "length_nt": len(output.predicted_dna),
        "formatted_output": formatted,
    }


# ── 分析函数 ──────────────────────────────────────────────────────────────────
def calc_gc(seq: str) -> float:
    gc = sum(1 for b in seq.upper() if b in "GC")
    return round(gc / len(seq) * 100, 2)

def calc_cai(dna: str) -> float:
    import math
    scores = []
    for i in range(0, len(dna) - 2, 3):
        codon = dna[i:i+3].upper()
        if codon in CODON_FREQ_HUMAN:
            scores.append(math.log(CODON_FREQ_HUMAN[codon]))
    return round(math.exp(sum(scores) / len(scores)), 3) if scores else 0.0

def design_oligos(dna: str, oligo_len: int = 60, overlap: int = 20) -> list:
    def rev_comp(s):
        comp = str.maketrans("ATGCatgc", "TACGtacg")
        return s.translate(comp)[::-1]

    oligos, step = [], oligo_len - overlap
    for i in range(0, len(dna), step):
        seq = dna[i:i + oligo_len]
        if len(seq) < 20:
            break
        is_fwd = len(oligos) % 2 == 0
        oligos.append({
            "id": len(oligos) + 1,
            "direction": "forward" if is_fwd else "reverse",
            "start": i + 1,
            "end": min(i + oligo_len, len(dna)),
            "sequence": seq if is_fwd else rev_comp(seq),
            "gc_pct": calc_gc(seq),
            "length": len(seq),
        })
    return oligos


# ── CLI ───────────────────────────────────────────────────────────────────────
def main():
    parser = argparse.ArgumentParser(
        description="DNAWorks Enhanced — CodonTransformer 集成后端"
    )
    parser.add_argument("--protein", type=str, help="蛋白质单字母序列")
    parser.add_argument(
        "--organism", type=str, default="Homo sapiens",
        help="目标宿主生物（默认: Homo sapiens）"
    )
    parser.add_argument(
        "--method", choices=["transformer", "classic"], default="transformer",
        help="优化方法: transformer（CodonTransformer）或 classic（最高频密码子）"
    )
    parser.add_argument(
        "--stochastic", action="store_true",
        help="使用随机采样而非确定性解码（仅 transformer 模式）"
    )
    parser.add_argument(
        "--temperature", type=float, default=0.2,
        help="采样温度（0.2=保守, 0.8=多样, 仅 stochastic 模式有效）"
    )
    parser.add_argument(
        "--oligo-len", type=int, default=60, help="寡核苷酸长度（默认60nt）"
    )
    parser.add_argument(
        "--overlap", type=int, default=20, help="重叠长度（默认20nt）"
    )
    parser.add_argument(
        "--list-organisms", action="store_true", help="列出所有支持的宿主生物"
    )
    parser.add_argument(
        "--output-format", choices=["json", "text"], default="text",
        help="输出格式"
    )
    args = parser.parse_args()

    if args.list_organisms:
        print("\n支持的宿主生物（CodonTransformer fine-tuned）:\n")
        for org in SUPPORTED_ORGANISMS:
            print(f"  · {org}")
        return

    if not args.protein:
        parser.error("请提供 --protein 参数")

    # 验证序列
    try:
        protein = validate_protein(args.protein)
    except ValueError as e:
        print(f"[错误] {e}", file=sys.stderr)
        sys.exit(1)

    # 运行优化
    result = {}
    if args.method == "transformer":
        try:
            result = run_codon_transformer(
                protein=protein,
                organism=args.organism,
                deterministic=not args.stochastic,
                temperature=args.temperature,
            )
        except ImportError as e:
            print(f"[警告] {e}\n[INFO] 回退到经典密码子优化...", file=sys.stderr)
            dna = classic_optimize(protein)
            result = {"method": "classic_fallback", "dna_sequence": dna}
    else:
        dna = classic_optimize(protein)
        result = {"method": "classic", "dna_sequence": dna}

    dna = result["dna_sequence"]
    result["gc_content"] = calc_gc(dna)
    result["cai"] = calc_cai(dna)
    result["oligos"] = design_oligos(dna, args.oligo_len, args.overlap)
    result["oligo_count"] = len(result["oligos"])

    # 输出
    if args.output_format == "json":
        print(json.dumps(result, ensure_ascii=False, indent=2))
    else:
        print(f"\n{'='*60}")
        print(f"  DNAWorks Enhanced — 密码子优化结果")
        print(f"{'='*60}")
        print(f"  方法:     {result['method']}")
        print(f"  生物:     {args.organism}")
        print(f"  蛋白质:   {len(protein)} aa")
        print(f"  DNA长度:  {len(dna)} nt")
        print(f"  GC含量:   {result['gc_content']}%")
        print(f"  CAI:      {result['cai']}")
        print(f"  寡核苷酸: {result['oligo_count']} 条")
        print(f"\n  DNA序列:")
        for i in range(0, len(dna), 60):
            print(f"  {i+1:>6}  {dna[i:i+60]}")
        print(f"\n  寡核苷酸列表:")
        for o in result["oligos"]:
            arrow = "→" if o["direction"] == "forward" else "←"
            print(f"  #{o['id']:>3} {arrow}  {o['sequence']}  GC:{o['gc_pct']}%")
        print(f"\n{'='*60}\n")


if __name__ == "__main__":
    main()
