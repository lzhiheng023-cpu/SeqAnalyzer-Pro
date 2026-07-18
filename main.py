import io
import os
import sys
import json
import base64
import shutil
import tempfile
import time
import threading
import webbrowser
import socket
import multiprocessing
from concurrent.futures import ProcessPoolExecutor, as_completed
from functools import wraps
from typing import List, Optional
from fastapi import FastAPI, HTTPException
from fastapi.responses import FileResponse, JSONResponse, StreamingResponse
from fastapi.middleware.cors import CORSMiddleware
from starlette.middleware.trustedhost import TrustedHostMiddleware
from pydantic import BaseModel, Field
from Bio.Align import PairwiseAligner
from Bio import SeqIO
from Bio.Seq import Seq

app = FastAPI()

app.add_middleware(
    CORSMiddleware,
    allow_origins=["http://127.0.0.1:8000", "http://localhost:8000"],
    allow_credentials=False,
    allow_methods=["GET", "POST", "PUT", "DELETE"],
    allow_headers=["Content-Type"],
)
app.add_middleware(TrustedHostMiddleware, allowed_hosts=["127.0.0.1", "localhost"])

# === 【核心修复 1】获取绝对物理路径，无惧任何运行方式 ===
if getattr(sys, 'frozen', False):
    BASE_DIR = os.path.dirname(sys.executable)
    RESOURCE_DIR = getattr(sys, '_MEIPASS', BASE_DIR)
else:
    BASE_DIR = os.path.dirname(os.path.abspath(__file__))
    RESOURCE_DIR = BASE_DIR

DB_FILE = os.path.join(BASE_DIR, "templates.json")
HTML_FILE = os.path.join(RESOURCE_DIR, "index.html")
DB_LOCK = threading.RLock()
DEFAULT_SERVER_PORT = 8000
MAX_PORT_ATTEMPTS = 20

print(f"[*] 软件运行根目录锁定为: {BASE_DIR}")
print(f"[*] 数据库文件锁定为: {DB_FILE}")
print(f"[*] 界面资源文件锁定为: {HTML_FILE}")

@app.get("/")
def serve_frontend():
    if os.path.exists(HTML_FILE):
        return FileResponse(
            HTML_FILE,
            headers={
                "Cache-Control": "no-store, no-cache, must-revalidate, max-age=0",
                "Pragma": "no-cache",
                "Expires": "0",
            },
        )
    return {"error": f"找不到界面文件，请确保 index.html 存在于: {HTML_FILE}"}

# === 【核心修复 2】装甲级防崩溃数据库读取 ===
def load_db():
    with DB_LOCK:
        if not os.path.exists(DB_FILE):
            return []
        try:
            with open(DB_FILE, "r", encoding="utf-8") as f:
                content = f.read().strip()
                if not content: # 防止文件是 0 字节的空文件
                    return []
                data = json.loads(content)
                if not isinstance(data, list):
                    raise ValueError("数据库顶层必须是数组")
                for item in data:
                    if not isinstance(item, dict):
                        raise ValueError("数据库模板记录格式错误")
                    if "category" not in item:
                        item["category"] = "默认酶库"
                return data
        except json.JSONDecodeError:
            print("[!] templates.json 文件内容损坏；原文件会保留，写入前会生成 .bak 备份。")
            return []
        except Exception as e:
            print(f"[!] 读取数据库发生未知错误: {e}")
            return []

def save_db(data):
    with DB_LOCK:
        temp_path = None
        try:
            db_dir = os.path.dirname(DB_FILE)
            os.makedirs(db_dir, exist_ok=True)
            with tempfile.NamedTemporaryFile(
                mode="w", encoding="utf-8", dir=db_dir,
                prefix=".templates-", suffix=".tmp", delete=False
            ) as temp_file:
                temp_path = temp_file.name
                json.dump(data, temp_file, ensure_ascii=False, indent=4)
                temp_file.flush()
                os.fsync(temp_file.fileno())
            if os.path.exists(DB_FILE):
                shutil.copy2(DB_FILE, DB_FILE + ".bak")
            os.replace(temp_path, DB_FILE)
            temp_path = None
            return True
        except Exception as e:
            print(f"[!] 写入数据库失败: {e}")
            return False
        finally:
            if temp_path and os.path.exists(temp_path):
                try:
                    os.unlink(temp_path)
                except OSError:
                    pass

def with_db_lock(func):
    @wraps(func)
    def wrapper(*args, **kwargs):
        with DB_LOCK:
            return func(*args, **kwargs)
    return wrapper

class Template(BaseModel):
    name: str
    seq: str
    is_aa: bool
    category: str = "默认酶库"

class TestSequence(BaseModel):
    file_name: str
    seq: str
    is_ab1: bool

class BatchSequenceInput(BaseModel):
    test_seqs: List[TestSequence]
    manual_wt_name: Optional[str] = None
    manual_wt_is_aa: Optional[bool] = None
    target_category: Optional[str] = None

class TemplateUpdateInput(BaseModel):
    original_name: str
    original_is_aa: bool
    template: Template

class QuickAlignInput(BaseModel):
    template: Template
    test_seq: TestSequence
    query_is_aa: bool = False

class LibrarySearchInput(BaseModel):
    seq: str
    is_aa: Optional[bool] = None
    limit: int = Field(default=10, ge=1, le=100)

AUTO_ALIGN_IDENTITY_THRESHOLD = 0.70

@app.get("/api/templates")
def get_templates():
    return load_db()

@app.post("/api/templates")
@with_db_lock
def add_template(template: Template):
    try:
        data = load_db()
        if any(
            t.get("name") == template.name and t.get("is_aa") == template.is_aa
            for t in data
        ):
            template_type = "AA" if template.is_aa else "DNA"
            return JSONResponse(
                status_code=409,
                content={
                    "status": "error",
                    "code": "template_conflict",
                    "message": f"已存在同名的 {template_type} 模板！"
                }
            )
        data.append(template.model_dump())
        if save_db(data):
            return {"status": "success"}
        else:
            return JSONResponse(
                status_code=500,
                content={
                    "status": "error",
                    "code": "template_write_failed",
                    "message": "写入文件失败，可能是权限被拒绝。"
                }
            )
    except Exception as e:
        return JSONResponse(
            status_code=500,
            content={
                "status": "error",
                "code": "template_create_failed",
                "message": f"服务器内部错误: {str(e)}"
            }
        )

@app.put("/api/templates")
@with_db_lock
def update_template(payload: TemplateUpdateInput):
    data = load_db()
    original_index = next((
        index for index, item in enumerate(data)
        if item.get("name") == payload.original_name
        and item.get("is_aa") == payload.original_is_aa
    ), None)

    if original_index is None:
        return JSONResponse(
            status_code=404,
            content={
                "status": "error",
                "code": "template_not_found",
                "message": "找不到要更新的原模板。"
            }
        )

    conflict = any(
        index != original_index
        and item.get("name") == payload.template.name
        and item.get("is_aa") == payload.template.is_aa
        for index, item in enumerate(data)
    )
    if conflict:
        template_type = "AA" if payload.template.is_aa else "DNA"
        return JSONResponse(
            status_code=409,
            content={
                "status": "error",
                "code": "template_conflict",
                "message": f"已存在同名的 {template_type} 模板，无法更新。"
            }
        )

    data[original_index] = payload.template.model_dump()
    if not save_db(data):
        return JSONResponse(
            status_code=500,
            content={
                "status": "error",
                "code": "template_write_failed",
                "message": "更新失败，写入权限受限。"
            }
        )
    return {"status": "success"}

@app.delete("/api/templates/{name}")
@with_db_lock
def delete_template(name: str, is_aa: Optional[bool] = None):
    data = load_db()
    matches = [
        item for item in data
        if item.get("name") == name
        and (is_aa is None or item.get("is_aa") == is_aa)
    ]
    if not matches:
        return JSONResponse(
            status_code=404,
            content={
                "status": "error",
                "code": "template_not_found",
                "message": "找不到要删除的模板。"
            }
        )
    if is_aa is None and len(matches) > 1:
        return JSONResponse(
            status_code=409,
            content={
                "status": "error",
                "code": "template_type_required",
                "message": "同名 DNA/AA 模板同时存在，请指定 is_aa 后再删除。"
            }
        )

    data = [
        item for item in data
        if not (
            item.get("name") == name
            and (is_aa is None or item.get("is_aa") == is_aa)
        )
    ]
    if save_db(data):
        return {"status": "success", "deleted": len(matches)}
    return JSONResponse(
        status_code=500,
        content={
            "status": "error",
            "code": "template_write_failed",
            "message": "删除失败，写入权限受限。"
        }
    )

def clean_sequence(raw_input: str) -> str:
    raw_input = raw_input.strip()
    if raw_input.startswith(">"):
        try:
            record = SeqIO.read(io.StringIO(raw_input), "fasta")
            return str(record.seq).upper()
        except ValueError:
            lines = [line for line in raw_input.split('\n') if not line.startswith('>')]
            return "".join(filter(str.isalpha, "".join(lines))).upper()
    else:
        return "".join(filter(str.isalpha, raw_input)).upper()

def translate_dna(dna_seq: str, frame: int = 0) -> str:
    trimmed_seq = dna_seq[frame:]
    pad_len = len(trimmed_seq) % 3
    if pad_len != 0: trimmed_seq += "N" * (3 - pad_len)
    return str(Seq(trimmed_seq).translate())

def get_aa_quality(dna_qual: list, frame: int = 0) -> list:
    if not dna_qual: return []
    trimmed_qual = dna_qual[frame:]
    aa_qual = []
    for i in range(0, len(trimmed_qual) - 2, 3):
        aa_qual.append(min(trimmed_qual[i:i+3]))
    if len(trimmed_qual) % 3 != 0:
        aa_qual.append(min(trimmed_qual[-(len(trimmed_qual)%3):]))
    return aa_qual

def map_quality_to_aligned(aligned_seq: str, raw_qual: list) -> list:
    mapped = []
    idx = 0
    for char in aligned_seq:
        if char == '-': mapped.append(-1)
        else:
            mapped.append(raw_qual[idx] if idx < len(raw_qual) else 40)
            idx += 1
    return mapped

def do_alignment(seq1: str, seq2: str, is_aa: bool = False):
    aligner = PairwiseAligner()
    aligner.mode = 'global'
    aligner.target_end_gap_score = 0.0
    aligner.query_end_gap_score = 0.0

    if is_aa:
        aligner.match_score = 3
        aligner.mismatch_score = -1
        aligner.open_gap_score = -5
        aligner.extend_gap_score = -0.5
    else:
        aligner.match_score = 2
        aligner.mismatch_score = -1
        aligner.open_gap_score = -2
        aligner.extend_gap_score = -0.5

    best_alignment = aligner.align(seq1, seq2)[0]
    wt_aligned = best_alignment[0]
    test_aligned = best_alignment[1]

    match_symbols = ""
    for w, t in zip(wt_aligned, test_aligned):
        if w == t and w != '-': match_symbols += "|"
        elif w != '-' and t != '-': match_symbols += "."
        else: match_symbols += " "

    return wt_aligned, match_symbols, test_aligned, best_alignment.score

def get_core_boundaries(aligned_str, gap_threshold=15, garbage_len=40):
    non_gap_indices = [i for i, char in enumerate(aligned_str) if char != '-']
    if not non_gap_indices: return 0, len(aligned_str) - 1
    blocks = []
    current_start = non_gap_indices[0]
    current_prev = non_gap_indices[0]
    for idx in non_gap_indices[1:]:
        if idx - current_prev > gap_threshold:
            blocks.append((current_start, current_prev))
            current_start = idx
        current_prev = idx
    blocks.append((current_start, current_prev))

    while len(blocks) > 1 and (blocks[0][1] - blocks[0][0] + 1) < garbage_len: blocks.pop(0)
    while len(blocks) > 1 and (blocks[-1][1] - blocks[-1][0] + 1) < garbage_len: blocks.pop(-1)
    return blocks[0][0], blocks[-1][1]

def calculate_identity(wt_aligned: str, test_aligned: str) -> float:
    wt_start, wt_end = get_core_boundaries(wt_aligned)
    seq_start, seq_end = get_core_boundaries(test_aligned)
    overlap_start = max(wt_start, seq_start)
    overlap_end = min(wt_end, seq_end)

    overlap_len = overlap_end - overlap_start + 1
    if overlap_len <= 0: return 0.0

    matches = 0
    for i in range(overlap_start, overlap_end + 1):
        if wt_aligned[i] == test_aligned[i] and wt_aligned[i] != '-':
            matches += 1

    return matches / overlap_len

def extract_mutations(wt_aligned: str, test_aligned: str, test_qual_aligned: list = None):
    mutations = []
    wt_pos = 1

    wt_start, wt_end = get_core_boundaries(wt_aligned)
    seq_start, seq_end = get_core_boundaries(test_aligned)
    overlap_start = max(wt_start, seq_start)
    overlap_end = min(wt_end, seq_end)

    for i in range(len(wt_aligned)):
        w = wt_aligned[i]
        t = test_aligned[i]
        is_valid_region = (overlap_start <= i <= overlap_end)

        if w == '-' and t != '-': pass
        elif w != '-' and t == '-': wt_pos += 1
        elif w != t:
            if is_valid_region:
                if test_qual_aligned:
                    q_center = test_qual_aligned[i] if i < len(test_qual_aligned) else 40
                    left_q = 40
                    for j in range(i - 1, -1, -1):
                        if j < len(test_qual_aligned) and test_qual_aligned[j] != -1:
                            left_q = test_qual_aligned[j]
                            break
                    right_q = 40
                    for k in range(i + 1, len(test_aligned)):
                        if k < len(test_qual_aligned) and test_qual_aligned[k] != -1:
                            right_q = test_qual_aligned[k]
                            break
                    final_q = min(q_center, left_q, right_q)
                else:
                    final_q = 40
                    q_center = 40

                mutations.append({
                    "type": "点突变", "pos": str(wt_pos), "wt_char": w, "mut_char": t,
                    "qual": final_q, "center_q": q_center
                })
            wt_pos += 1
        else:
            wt_pos += 1
    return mutations

def prefer_dna_variants(templates):
    """候选集内同名 DNA/AA 变体同时存在时仅保留 DNA。

    先在调用处完成分类或手动模板筛选，因此不会让其他分类中的
    DNA 模板压制当前分类的 AA 模板。无同名变体时保持原顺序不变。
    """
    dna_names = {
        item.get("name") for item in templates
        if item.get("is_aa") is False
    }
    return [
        item for item in templates
        if not (item.get("is_aa") is True and item.get("name") in dna_names)
    ]

def process_single_seq(test_item, templates, is_auto_mode, manual_wt_name, target_category):
    file_name = test_item["file_name"]
    seq_data = test_item["seq"]
    is_ab1 = test_item["is_ab1"]

    current_test_qual = []
    if is_ab1:
        try:
            ab1_bytes = base64.b64decode(seq_data)
            record = SeqIO.read(io.BytesIO(ab1_bytes), "abi")
            current_test_dna = str(record.seq).upper()
            current_test_qual = record.letter_annotations["phred_quality"]
        except Exception as e:
            return {"file_name": file_name, "error": f"ABI解析失败: {str(e)}"}
    else:
        current_test_dna = clean_sequence(seq_data)
        current_test_qual = [40] * len(current_test_dna)

    best_item_score = -9999
    best_item_identity = 0.0
    best_item_template_result = None

    templates_to_try = templates
    if is_auto_mode:
        if target_category and target_category != "all":
            templates_to_try = [t for t in templates if t.get("category", "默认酶库") == target_category]
    else:
        templates_to_try = [t for t in templates if t["name"] == manual_wt_name]

    templates_to_try = prefer_dna_variants(templates_to_try)

    if not templates_to_try:
        return {"file_name": file_name, "error": "所选酶库内没有任何模板，无法匹配。"}

    for template in templates_to_try:
        wt_clean = clean_sequence(template["seq"])
        current_result = {
            "file_name": file_name,
            "template_name": template["name"],
            "wt_is_aa": template["is_aa"],
            "nt_data": None, "aa_data": None, "best_frame": "+1"
        }

        if template["is_aa"]:
            current_max_score = -9999
            for orientation in ['forward', 'reverse']:
                if orientation == 'forward':
                    t_dna = current_test_dna
                    t_qual = current_test_qual
                else:
                    t_dna = str(Seq(current_test_dna).reverse_complement())
                    t_qual = current_test_qual[::-1]

                wt_aa = wt_clean
                for frame in range(3):
                    test_aa = translate_dna(t_dna, frame)
                    aa_wt, aa_match, aa_test, aa_score = do_alignment(wt_aa, test_aa, is_aa=True)
                    if aa_score > current_max_score:
                        current_max_score = aa_score
                        aa_qual_raw = get_aa_quality(t_qual, frame)
                        aa_qual_aligned = map_quality_to_aligned(aa_test, aa_qual_raw)
                        current_result["aa_data"] = {
                            "wt_aligned": aa_wt, "match_symbols": aa_match, "test_aligned": aa_test,
                            "test_qual": aa_qual_aligned,
                            "mutations": extract_mutations(aa_wt, aa_test, aa_qual_aligned)
                        }
                        sign = "+" if orientation == 'forward' else "-"
                        current_result["best_frame"] = f"{sign}{frame + 1}"
            current_identity = calculate_identity(current_result["aa_data"]["wt_aligned"], current_result["aa_data"]["test_aligned"])
        else:
            wt_dna = wt_clean
            current_max_nt_score = -9999
            best_aa_score = -9999

            for orientation in ['forward', 'reverse']:
                if orientation == 'forward':
                    t_dna = current_test_dna
                    t_qual = current_test_qual
                else:
                    t_dna = str(Seq(current_test_dna).reverse_complement())
                    t_qual = current_test_qual[::-1]

                nt_wt, nt_match, nt_test, nt_score = do_alignment(wt_dna, t_dna, is_aa=False)
                if nt_score > current_max_nt_score:
                    current_max_nt_score = nt_score
                    nt_qual_aligned = map_quality_to_aligned(nt_test, t_qual)
                    current_result["nt_data"] = {
                        "wt_aligned": nt_wt, "match_symbols": nt_match, "test_aligned": nt_test,
                        "test_qual": nt_qual_aligned,
                        "mutations": extract_mutations(nt_wt, nt_test, nt_qual_aligned)
                    }
                    current_identity = calculate_identity(nt_wt, nt_test)

                wt_aa = translate_dna(wt_dna, frame=0)
                for frame in range(3):
                    test_aa = translate_dna(t_dna, frame)
                    aa_wt, aa_match, aa_test, aa_score = do_alignment(wt_aa, test_aa, is_aa=True)
                    if aa_score > best_aa_score:
                        best_aa_score = aa_score
                        aa_qual_raw = get_aa_quality(t_qual, frame)
                        aa_qual_aligned = map_quality_to_aligned(aa_test, aa_qual_raw)
                        current_result["aa_data"] = {
                            "wt_aligned": aa_wt, "match_symbols": aa_match, "test_aligned": aa_test,
                            "test_qual": aa_qual_aligned,
                            "mutations": extract_mutations(aa_wt, aa_test, aa_qual_aligned)
                        }
                        sign = "+" if orientation == 'forward' else "-"
                        current_result["best_frame"] = f"{sign}{frame + 1}"
            current_max_score = current_max_nt_score

        if is_auto_mode and current_identity < AUTO_ALIGN_IDENTITY_THRESHOLD:
            continue

        if current_max_score > best_item_score:
            best_item_score = current_max_score
            best_item_identity = current_identity
            best_item_template_result = current_result

    if is_auto_mode and best_item_template_result is None:
         return {
             "file_name": file_name,
             "template_name": "匹配失败",
             "error": "相似度过低 (一致度不足 70%)，非同源序列。请核实文件或手动指定模板。"
         }
    return best_item_template_result

DNA_SEARCH_ALPHABET = set("ACGTRYSWKMBDHVNU")
AA_SEARCH_ALPHABET = set("ABCDEFGHIKLMNPQRSTVWXYZBJOU")

def infer_query_is_aa(cleaned_seq: str) -> bool:
    """仅在请求未显式给出 is_aa 时使用。

    只含 IUPAC DNA/RNA 字符时默认为核酸；对于恰好只由这些字母
    组成的蛋白质序列，调用方应显式传 is_aa=true 消除歧义。
    """
    return not set(cleaned_seq).issubset(DNA_SEARCH_ALPHABET)

def get_library_alignment(query_seq: str, query_is_aa: bool, template: dict):
    template_seq = clean_sequence(template["seq"])
    if not template_seq:
        raise ValueError("模板序列为空")

    template_is_aa = template["is_aa"]
    best = None

    def consider(wt_seq: str, test_seq: str, alignment_is_aa: bool, frame_label: str):
        nonlocal best
        wt_aligned, match_symbols, test_aligned, score = do_alignment(
            wt_seq, test_seq, is_aa=alignment_is_aa
        )
        identity = calculate_identity(wt_aligned, test_aligned)
        candidate = {
            "identity": float(identity),
            "score": float(score),
            "best_frame": frame_label,
            "alignment": {
                "wt_aligned": wt_aligned,
                "match_symbols": match_symbols,
                "test_aligned": test_aligned
            }
        }
        if best is None or (candidate["identity"], candidate["score"]) > (
            best["identity"], best["score"]
        ):
            best = candidate

    if query_is_aa:
        # AA 查询与 DNA 模板比较时，沿用现有分析对 WT DNA frame 0 的约定。
        wt_aa = template_seq if template_is_aa else translate_dna(template_seq, frame=0)
        consider(wt_aa, query_seq, True, "AA")
    elif template_is_aa:
        # DNA 查询对 AA 模板：扫描正反向共 6 个读码框。
        for orientation in ("forward", "reverse"):
            oriented_query = (
                query_seq if orientation == "forward"
                else str(Seq(query_seq).reverse_complement())
            )
            sign = "+" if orientation == "forward" else "-"
            for frame in range(3):
                consider(
                    template_seq,
                    translate_dna(oriented_query, frame),
                    True,
                    f"{sign}{frame + 1}"
                )
    else:
        # DNA 查询对 DNA 模板：比较正向和反向互补。
        consider(template_seq, query_seq, False, "+1")
        consider(
            template_seq,
            str(Seq(query_seq).reverse_complement()),
            False,
            "-1"
        )

    return best

@app.post("/api/quick-align")
def quick_align(payload: QuickAlignInput):
    if not clean_sequence(payload.template.seq):
        raise HTTPException(status_code=400, detail="临时模板序列为空。")
    if not payload.test_seq.is_ab1 and not clean_sequence(payload.test_seq.seq):
        raise HTTPException(status_code=400, detail="待测文本序列为空。")

    if payload.query_is_aa:
        if payload.test_seq.is_ab1:
            raise HTTPException(status_code=400, detail="AB1/ABI 色谱文件只能作为 DNA 查询序列。")
        try:
            template_seq = clean_sequence(payload.template.seq)
            query_seq = clean_sequence(payload.test_seq.seq)
            wt_aa = (
                template_seq
                if payload.template.is_aa
                else translate_dna(template_seq, frame=0)
            )
            aa_wt, aa_match, aa_test, _ = do_alignment(
                wt_aa, query_seq, is_aa=True
            )
            return {
                "file_name": payload.test_seq.file_name,
                "template_name": payload.template.name,
                "wt_is_aa": payload.template.is_aa,
                "query_is_aa": True,
                "nt_data": None,
                "aa_data": {
                    "wt_aligned": aa_wt,
                    "match_symbols": aa_match,
                    "test_aligned": aa_test,
                    "test_qual": [],
                    "mutations": extract_mutations(aa_wt, aa_test),
                },
                "best_frame": "AA",
            }
        except Exception as exc:
            raise HTTPException(status_code=400, detail=f"AA 快速比对失败: {str(exc)}") from exc

    try:
        result = process_single_seq(
            payload.test_seq.model_dump(),
            [payload.template.model_dump()],
            False,
            payload.template.name,
            payload.template.category
        )
    except Exception as exc:
        raise HTTPException(status_code=400, detail=f"快速比对失败: {str(exc)}") from exc

    if result is None:
        raise HTTPException(status_code=500, detail="快速比对未产生结果。")
    if result.get("error"):
        return JSONResponse(status_code=400, content=result)
    return result

@app.post("/api/library-search")
def library_search(payload: LibrarySearchInput):
    if payload.limit < 1 or payload.limit > 100:
        raise HTTPException(status_code=422, detail="limit 必须在 1 到 100 之间。")

    query_seq = clean_sequence(payload.seq)
    if not query_seq:
        raise HTTPException(status_code=400, detail="查询序列为空。")

    query_is_aa = payload.is_aa if payload.is_aa is not None else infer_query_is_aa(query_seq)
    allowed_alphabet = AA_SEARCH_ALPHABET if query_is_aa else DNA_SEARCH_ALPHABET
    invalid_chars = sorted(set(query_seq) - allowed_alphabet)
    if invalid_chars:
        query_type = "AA" if query_is_aa else "DNA"
        raise HTTPException(
            status_code=400,
            detail=f"{query_type} 查询序列含有非法字符: {''.join(invalid_chars)}"
        )

    templates = prefer_dna_variants(load_db())
    if not templates:
        raise HTTPException(status_code=404, detail="本地模板库为空。")

    results = []
    for template in templates:
        try:
            match = get_library_alignment(query_seq, query_is_aa, template)
        except Exception as exc:
            print(f"[!] 跳过无法检索的模板 {template.get('name', '<unnamed>')}: {exc}")
            continue
        if match is None:
            continue
        results.append({
            "template_name": template["name"],
            "category": template.get("category", "默认酶库"),
            "template_is_aa": template["is_aa"],
            "query_is_aa": query_is_aa,
            **match
        })

    if not results:
        raise HTTPException(status_code=422, detail="模板库中没有可用于比对的有效模板。")

    results.sort(key=lambda item: (item["identity"], item["score"]), reverse=True)
    return {"query_is_aa": query_is_aa, "results": results[:payload.limit]}

def alignment_stream_generator(data: BatchSequenceInput):
    templates_data = load_db()
    if not templates_data:
        yield json.dumps({"type": "error", "message": "本地模板库为空，请先保存原始序列！"}) + "\n"
        return

    if not data.test_seqs:
        yield json.dumps({"type": "error", "message": "未收到测序文件！"}) + "\n"
        return

    total = len(data.test_seqs)
    yield json.dumps({"type": "start", "total": total}) + "\n"

    is_auto_mode = not (data.manual_wt_name and data.manual_wt_name != "auto")
    # 自动模式继续执行“同名优先 DNA”；明确指定单模板时允许用户精确选择
    # 同名的 AA 变体。旧版前端不发送该字段，仍保持原来的 DNA 优先行为。
    if not is_auto_mode and data.manual_wt_is_aa is not None:
        templates_data = [
            template for template in templates_data
            if template.get("name") != data.manual_wt_name
            or bool(template.get("is_aa")) == data.manual_wt_is_aa
        ]
    max_workers = max(1, multiprocessing.cpu_count() - 2)

    with ProcessPoolExecutor(max_workers=max_workers) as executor:
        futures = []
        for test_item in data.test_seqs:
            futures.append(executor.submit(
                process_single_seq,
                test_item.model_dump(),
                templates_data,
                is_auto_mode,
                data.manual_wt_name,
                data.target_category
            ))

        completed = 0
        for _ in as_completed(futures):
            completed += 1
            yield json.dumps({"type": "progress", "completed": completed, "total": total}) + "\n"

        final_results = []
        for future in futures:
            try:
                final_results.append(future.result())
            except Exception as e:
                final_results.append({"error": f"进程崩溃: {str(e)}"})

    yield json.dumps({"type": "finish", "results": final_results}) + "\n"

@app.post("/api/align")
def perform_alignment(data: BatchSequenceInput):
    return StreamingResponse(alignment_stream_generator(data), media_type="application/x-ndjson")

def find_available_port(start_port: int = DEFAULT_SERVER_PORT) -> int:
    """优先使用 8000；若被旧实例占用，则顺延寻找本机可用端口。"""
    for port in range(start_port, start_port + MAX_PORT_ATTEMPTS):
        with socket.socket(socket.AF_INET, socket.SOCK_STREAM) as probe:
            try:
                probe.bind(("127.0.0.1", port))
            except OSError:
                continue
            return port
    raise RuntimeError(
        f"端口 {start_port}-{start_port + MAX_PORT_ATTEMPTS - 1} 均被占用，无法启动分析服务。"
    )

def open_browser(port: int):
    time.sleep(1.5)
    launch_token = time.time_ns()
    webbrowser.open(f"http://127.0.0.1:{port}/?launch={launch_token}", new=2)

if __name__ == "__main__":
    multiprocessing.freeze_support()
    try:
        server_port = find_available_port()
    except RuntimeError as exc:
        print(f"[!] {exc}")
        raise SystemExit(1) from exc
    if server_port != DEFAULT_SERVER_PORT:
        print(
            f"[!] 端口 {DEFAULT_SERVER_PORT} 已被占用，"
            f"本次自动改用 http://127.0.0.1:{server_port}"
        )
    if os.environ.get("SEQ_ANALYZER_NO_BROWSER") != "1":
        threading.Thread(target=open_browser, args=(server_port,), daemon=True).start()
    import uvicorn
    uvicorn.run(app, host="127.0.0.1", port=server_port)
