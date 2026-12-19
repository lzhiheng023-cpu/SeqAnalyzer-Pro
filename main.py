import io
import os
import sys
import json
import base64
import re
import hashlib
import shutil
import tempfile
import time
import threading
import webbrowser
import socket
import uuid
import zipfile
import posixpath
import multiprocessing
import xml.etree.ElementTree as ET
from xml.sax.saxutils import escape as xml_escape, quoteattr as xml_quoteattr
from datetime import datetime, timezone
from concurrent.futures import ProcessPoolExecutor, as_completed
from functools import wraps
from typing import List, Optional
from fastapi import FastAPI, HTTPException, Request
from fastapi.responses import FileResponse, JSONResponse, StreamingResponse, Response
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
KEY_MUTANTS_FILE = os.path.join(BASE_DIR, "key_mutants.json")
HTML_FILE = os.path.join(RESOURCE_DIR, "index.html")
FEATURE_LIBRARY_FILE = os.path.join(RESOURCE_DIR, "feature-library.json")
MUSIC_DIR = os.environ.get("SEQ_ANALYZER_MUSIC_DIR") or os.path.join(BASE_DIR, "music")
AUDIO_MIME_TYPES = {
    ".mp3": "audio/mpeg",
    ".wav": "audio/wav",
    ".ogg": "audio/ogg",
    ".opus": "audio/ogg",
    ".m4a": "audio/mp4",
    ".aac": "audio/aac",
    ".flac": "audio/flac",
}
DB_LOCK = threading.RLock()
KEY_MUTANTS_LOCK = threading.RLock()
DEFAULT_SERVER_PORT = 8000
MAX_PORT_ATTEMPTS = 20

print(f"[*] 软件运行根目录锁定为: {BASE_DIR}")
print(f"[*] 数据库文件锁定为: {DB_FILE}")
print(f"[*] 关键突变体记录文件锁定为: {KEY_MUTANTS_FILE}")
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

def load_key_mutants():
    with KEY_MUTANTS_LOCK:
        if not os.path.exists(KEY_MUTANTS_FILE):
            return []
        try:
            with open(KEY_MUTANTS_FILE, "r", encoding="utf-8") as f:
                content = f.read().strip()
                if not content:
                    return []
                data = json.loads(content)
                if not isinstance(data, list):
                    raise ValueError("关键突变体记录顶层必须是数组")
                return [item for item in data if isinstance(item, dict)]
        except json.JSONDecodeError:
            print("[!] key_mutants.json 文件内容损坏；原文件会保留，写入前会生成 .bak 备份。")
            return []
        except Exception as e:
            print(f"[!] 读取关键突变体记录发生未知错误: {e}")
            return []

def save_key_mutants(data):
    with KEY_MUTANTS_LOCK:
        temp_path = None
        try:
            db_dir = os.path.dirname(KEY_MUTANTS_FILE)
            os.makedirs(db_dir, exist_ok=True)
            with tempfile.NamedTemporaryFile(
                mode="w", encoding="utf-8", dir=db_dir,
                prefix=".key_mutants-", suffix=".tmp", delete=False
            ) as temp_file:
                temp_path = temp_file.name
                json.dump(data, temp_file, ensure_ascii=False, indent=4)
                temp_file.flush()
                os.fsync(temp_file.fileno())
            if os.path.exists(KEY_MUTANTS_FILE):
                shutil.copy2(KEY_MUTANTS_FILE, KEY_MUTANTS_FILE + ".bak")
            os.replace(temp_path, KEY_MUTANTS_FILE)
            temp_path = None
            return True
        except Exception as e:
            print(f"[!] 写入关键突变体记录失败: {e}")
            return False
        finally:
            if temp_path and os.path.exists(temp_path):
                try:
                    os.unlink(temp_path)
                except OSError:
                    pass

def with_key_mutants_lock(func):
    @wraps(func)
    def wrapper(*args, **kwargs):
        with KEY_MUTANTS_LOCK:
            return func(*args, **kwargs)
    return wrapper

def now_iso() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="seconds")

class Template(BaseModel):
    name: str
    seq: str
    is_aa: bool
    category: str = "默认酶库"

class TemplateAaInput(BaseModel):
    seq: str
    is_aa: bool

class KeyMutationInput(BaseModel):
    position: int = Field(ge=1)
    wt: str
    mut: str
    codon: str = ""
    modified_nt_seq: str = ""

class LinkedResultInput(BaseModel):
    file_name: str
    source: str = ""
    template_name: str = ""
    wt_is_aa: bool = False
    best_frame: str = ""
    has_quality: bool = False
    query_is_aa: bool = False
    nt_data: Optional[dict] = None
    aa_data: Optional[dict] = None

class KeyMutantInput(BaseModel):
    name: str
    category: str
    template_name: str
    template_is_aa: bool = True
    aa_sequence: str = ""
    mutations: List[KeyMutationInput] = Field(default_factory=list)

class PlasmidFeatureDetectInput(BaseModel):
    sequence: str
    topology: str = "circular"
    plasmid_type: Optional[str] = "generic"

class PlasmidCompareInput(BaseModel):
    sequence: str
    topology: str = "circular"
    template: Template
    preferred_candidate_id: Optional[str] = None

class XlsxImportInput(BaseModel):
    file_name: str = ""
    content_base64: str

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
DNA_SEARCH_ALPHABET = set("ACGTRYSWKMBDHVNU")
AA_SEARCH_ALPHABET = set("ABCDEFGHIKLMNPQRSTVWXYZBJOU")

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

@app.post("/api/template-aa")
def get_template_aa_sequence(payload: TemplateAaInput):
    seq = clean_sequence(payload.seq)
    if not seq:
        raise HTTPException(status_code=400, detail="模板序列为空。")
    if payload.is_aa:
        return {"aa_sequence": seq, "length": len(seq)}
    try:
        aa_seq = translate_dna(seq, 0)
    except ValueError as exc:
        raise HTTPException(status_code=400, detail=str(exc)) from exc
    return {"aa_sequence": aa_seq, "length": len(aa_seq)}

def resolve_enzyme_aa_sequence(template_name: str, template_is_aa: bool) -> str:
    for item in load_db():
        if item.get("name") == template_name and bool(item.get("is_aa")) == bool(template_is_aa):
            seq = clean_sequence(item.get("seq", ""))
            if not seq:
                return ""
            if template_is_aa:
                return seq
            try:
                return translate_dna(seq, 0)
            except ValueError:
                return ""
    return ""

def build_linked_result(payload: LinkedResultInput) -> dict:
    record = payload.model_dump()
    record["id"] = uuid.uuid4().hex
    record["linked_at"] = now_iso()
    return record

@app.get("/api/key-mutants")
def get_key_mutants():
    return load_key_mutants()

@app.post("/api/key-mutants")
@with_key_mutants_lock
def create_key_mutant(payload: KeyMutantInput):
    name = payload.name.strip()
    category = payload.category.strip()
    template_name = payload.template_name.strip()
    if not name or not category or not template_name:
        raise HTTPException(status_code=422, detail="突变体名称、所属酶库和具体基因模板不能为空。")

    data = load_key_mutants()
    if any(item.get("name") == name for item in data):
        return JSONResponse(
            status_code=409,
            content={
                "status": "error",
                "code": "key_mutant_conflict",
                "message": f"已存在同名的关键突变体：{name}"
            }
        )

    aa_sequence = payload.aa_sequence.strip().upper()
    if not aa_sequence:
        aa_sequence = resolve_enzyme_aa_sequence(template_name, payload.template_is_aa)
    if aa_sequence and any(
        mutation.position > len(aa_sequence) for mutation in payload.mutations
    ):
        raise HTTPException(status_code=422, detail="突变位点超出氨基酸序列长度。")

    timestamp = now_iso()
    record = {
        "id": uuid.uuid4().hex,
        "name": name,
        "category": category,
        "template_name": template_name,
        "template_is_aa": bool(payload.template_is_aa),
        "aa_sequence": aa_sequence,
        "mutations": [mutation.model_dump() for mutation in payload.mutations],
        "linked_results": [],
        "created_at": timestamp,
        "updated_at": timestamp,
    }
    data.append(record)
    if not save_key_mutants(data):
        return JSONResponse(
            status_code=500,
            content={
                "status": "error",
                "code": "key_mutant_write_failed",
                "message": "写入关键突变体记录失败，可能是权限受限。"
            }
        )
    return record

@app.delete("/api/key-mutants/{mutant_id}")
@with_key_mutants_lock
def delete_key_mutant(mutant_id: str):
    data = load_key_mutants()
    remaining = [item for item in data if item.get("id") != mutant_id]
    if len(remaining) == len(data):
        return JSONResponse(
            status_code=404,
            content={
                "status": "error",
                "code": "key_mutant_not_found",
                "message": "找不到要删除的关键突变体。"
            }
        )
    if not save_key_mutants(remaining):
        return JSONResponse(
            status_code=500,
            content={
                "status": "error",
                "code": "key_mutant_write_failed",
                "message": "删除关键突变体失败，写入权限受限。"
            }
        )
    return {"status": "success"}

@app.post("/api/key-mutants/{mutant_id}/links")
@with_key_mutants_lock
def link_key_mutant_result(mutant_id: str, payload: LinkedResultInput):
    data = load_key_mutants()
    target = next((item for item in data if item.get("id") == mutant_id), None)
    if target is None:
        return JSONResponse(
            status_code=404,
            content={
                "status": "error",
                "code": "key_mutant_not_found",
                "message": "找不到要关联的关键突变体。"
            }
        )
    target.setdefault("linked_results", []).append(build_linked_result(payload))
    target["updated_at"] = now_iso()
    if not save_key_mutants(data):
        return JSONResponse(
            status_code=500,
            content={
                "status": "error",
                "code": "key_mutant_write_failed",
                "message": "保存测序结果关联失败，写入权限受限。"
            }
        )
    return target

@app.delete("/api/key-mutants/{mutant_id}/links/{link_id}")
@with_key_mutants_lock
def unlink_key_mutant_result(mutant_id: str, link_id: str):
    data = load_key_mutants()
    target = next((item for item in data if item.get("id") == mutant_id), None)
    if target is None:
        return JSONResponse(
            status_code=404,
            content={
                "status": "error",
                "code": "key_mutant_not_found",
                "message": "找不到要操作的关键突变体。"
            }
        )
    links = target.get("linked_results", [])
    remaining = [link for link in links if link.get("id") != link_id]
    if len(remaining) == len(links):
        return JSONResponse(
            status_code=404,
            content={
                "status": "error",
                "code": "linked_result_not_found",
                "message": "找不到要取消关联的测序结果。"
            }
        )
    target["linked_results"] = remaining
    target["updated_at"] = now_iso()
    if not save_key_mutants(data):
        return JSONResponse(
            status_code=500,
            content={
                "status": "error",
                "code": "key_mutant_write_failed",
                "message": "取消测序结果关联失败，写入权限受限。"
            }
        )
    return target

# === Key mutant XLSX import / export (same sheet-per-category convention as template library) ===
KEY_MUTANT_HEADER_FIELDS = {
    "id": {"id", "name", "名称", "突变体名称", "关键突变体名称", "mutant", "mutant_name"},
    "template": {"template", "template_name", "模板", "基因模板", "具体基因模板", "模板名称", "基因模板名称"},
    "type": {"type", "template_type", "类型", "模板类型", "序列类型"},
    "mutations": {"mutations", "mutation", "突变", "突变位点", "突变信息"},
    "aa_sequence": {"aa_sequence", "aa_seq", "氨基酸序列", "protein_sequence", "aa序列"},
}

def _normalize_key_mutant_header(value: str) -> str:
    return str(value or "").strip().lower().replace(" ", "").replace("_", "_")

def _parse_key_mutant_mutations(raw_text: str) -> List[dict]:
    text = str(raw_text or "").strip()
    if not text:
        return []
    parts = [part.strip() for part in re.split(r"[;；,，\n\r]+", text) if part.strip()]
    mutations = []
    used_positions = set()
    for part in parts:
        normalized = (
            part.strip()
            .replace("（", "(")
            .replace("）", ")")
            .replace("：", ":")
            .replace(" ", "")
        )
        matched = re.fullmatch(
            r"([A-Za-z*])(\d+)([A-Za-z*])(?:\(([A-Za-z0-9]+)\)|:([A-Za-z0-9]+))?",
            normalized
        )
        if not matched:
            raise ValueError(f"无法解析突变格式: {part}")
        wt_char, position_text, mut_char, codon_a, codon_b = matched.groups()
        position = int(position_text)
        if position < 1:
            raise ValueError(f"突变位点必须大于 0: {part}")
        if position in used_positions:
            raise ValueError(f"存在重复突变位点: {position}")
        wt_char = wt_char.upper()
        mut_char = mut_char.upper()
        codon = str(codon_a or codon_b or "").strip().upper().replace("U", "T")
        if codon:
            if len(codon) != 3 or any(base not in "ACGT" for base in codon):
                raise ValueError(f"突变 {part} 的密码子无效")
            try:
                translated = translate_dna(codon, 0).strip()
            except ValueError as exc:
                raise ValueError(f"突变 {part} 的密码子无效: {exc}") from exc
            if translated != mut_char:
                raise ValueError(f"密码子 {codon} 不编码突变后氨基酸 {mut_char}")
        used_positions.add(position)
        mutations.append({
            "position": position,
            "wt": wt_char,
            "mut": mut_char,
            "codon": codon,
            "modified_nt_seq": "",
        })
    mutations.sort(key=lambda item: item["position"])
    return mutations

def _format_key_mutant_mutations(mutations: List[dict]) -> str:
    parts = []
    for mutation in mutations or []:
        wt_char = str(mutation.get("wt", "") or "").strip()
        mut_char = str(mutation.get("mut", "") or "").strip()
        position = mutation.get("position", "")
        codon = str(mutation.get("codon", "") or "").strip().upper()
        item = f"{wt_char}{position}{mut_char}"
        if codon:
            item += f"({codon})"
        parts.append(item)
    return "; ".join(parts)

def _key_mutant_header_map(row: List[str]) -> Optional[dict]:
    normalized = [_normalize_key_mutant_header(cell) for cell in row]
    if not normalized:
        return None
    first = normalized[0]
    if first not in KEY_MUTANT_HEADER_FIELDS["id"]:
        return None
    mapping = {}
    for field, aliases in KEY_MUTANT_HEADER_FIELDS.items():
        for index, cell in enumerate(normalized):
            if cell in aliases:
                mapping[field] = index
                break
    if "template" not in mapping and "mutations" not in mapping and "type" not in mapping:
        return None
    return mapping

def _build_key_mutant_export_sheets(mutants: List[dict]) -> List[tuple]:
    grouped = {}
    for item in mutants:
        category = str(item.get("category") or "默认酶库").strip() or "默认酶库"
        grouped.setdefault(category, []).append(item)
    sheets = []
    for category in sorted(grouped):
        rows = [["id", "template", "type", "mutations", "aa_sequence"]]
        for item in sorted(grouped[category], key=lambda entry: str(entry.get("name", ""))):
            rows.append([
                str(item.get("name", "")),
                str(item.get("template_name", "")),
                "aa" if item.get("template_is_aa", True) else "dna",
                _format_key_mutant_mutations(item.get("mutations", [])),
                str(item.get("aa_sequence", "") or ""),
            ])
        sheets.append((category, rows))
    return sheets

@app.post("/api/key-mutants/import-xlsx")
@with_key_mutants_lock
def import_key_mutants_xlsx(payload: XlsxImportInput):
    try:
        raw_data = base64.b64decode(payload.content_base64, validate=True)
    except Exception as exc:
        raise HTTPException(status_code=400, detail="XLSX 内容无法解码。") from exc
    try:
        sheets = parse_xlsx_workbook(raw_data)
    except ValueError as exc:
        raise HTTPException(status_code=400, detail=str(exc)) from exc
    except Exception as exc:
        raise HTTPException(status_code=400, detail=f"无法解析 XLSX 文件: {exc}") from exc

    data = load_key_mutants()
    existing_names = {str(item.get("name", "")) for item in data}
    templates = load_db()
    added_records = []
    skipped = []
    default_columns = {"id": 0, "template": 1, "type": 2, "mutations": 3, "aa_sequence": 4}
    for sheet_name, rows in sheets:
        category = str(sheet_name or "默认酶库").strip() or "默认酶库"
        column_map = dict(default_columns)
        header_pending = True
        for row_index, row in enumerate(rows, 1):
            raw_values = [str(cell).strip() if cell is not None else "" for cell in row]
            if not any(raw_values):
                continue
            if header_pending:
                header_pending = False
                detected = _key_mutant_header_map(raw_values)
                if detected is not None:
                    column_map = dict(default_columns)
                    column_map.update(detected)
                    continue
            def cell(field: str) -> str:
                index = column_map.get(field)
                if index is None or index < 0 or index >= len(raw_values):
                    return ""
                return raw_values[index]
            name = cell("id").strip()
            template_name = cell("template").strip()
            type_raw = cell("type").strip()
            mutations_raw = cell("mutations").strip()
            aa_sequence_raw = cell("aa_sequence").strip()
            if not name or not template_name:
                skipped.append({"sheet": category, "row": row_index, "reason": "缺少 id 或 template"})
                continue
            if name in existing_names:
                skipped.append({"sheet": category, "row": row_index, "reason": "已存在同名关键突变体"})
                continue
            type_key = type_raw.lower().replace(" ", "")
            matched_templates = [item for item in templates if str(item.get("name", "")) == template_name]
            if type_key in {"aa", "protein", "蛋白", "氨基酸"}:
                template_is_aa = True
            elif type_key in {"dna", "nt", "核酸", "核苷酸"}:
                template_is_aa = False
            elif not type_key:
                same_name_types = {bool(item.get("is_aa")) for item in matched_templates}
                template_is_aa = next(iter(same_name_types)) if len(same_name_types) == 1 else True
            else:
                skipped.append({"sheet": category, "row": row_index, "reason": f"无法识别模板类型: {type_raw}"})
                continue
            try:
                mutations = _parse_key_mutant_mutations(mutations_raw)
            except ValueError as exc:
                skipped.append({"sheet": category, "row": row_index, "reason": str(exc)})
                continue
            if aa_sequence_raw:
                aa_sequence = "".join(aa_sequence_raw.split()).upper()
            else:
                aa_sequence = resolve_enzyme_aa_sequence(template_name, template_is_aa)
            if aa_sequence and any(mutation["position"] > len(aa_sequence) for mutation in mutations):
                skipped.append({"sheet": category, "row": row_index, "reason": "突变位点超出氨基酸序列长度"})
                continue
            timestamp = now_iso()
            record = {
                "id": uuid.uuid4().hex,
                "name": name,
                "category": category,
                "template_name": template_name,
                "template_is_aa": bool(template_is_aa),
                "aa_sequence": aa_sequence,
                "mutations": mutations,
                "linked_results": [],
                "created_at": timestamp,
                "updated_at": timestamp,
            }
            data.append(record)
            added_records.append(record)
            existing_names.add(name)
    if added_records:
        if not save_key_mutants(data):
            return JSONResponse(
                status_code=500,
                content={
                    "status": "error",
                    "code": "key_mutant_write_failed",
                    "message": "写入关键突变体记录失败，可能是权限受限。"
                }
            )
    return {
        "status": "success",
        "added": len(added_records),
        "skipped": skipped,
        "categories": sorted({record["category"] for record in added_records}),
    }

@app.get("/api/key-mutants/export-xlsx")
def export_key_mutants_xlsx(category: Optional[str] = None):
    mutants = load_key_mutants()
    if category and category not in {"all", "__all__"}:
        mutants = [
            item for item in mutants
            if (item.get("category") or "默认酶库") == category
        ]
    if not mutants:
        raise HTTPException(status_code=404, detail="没有可导出的关键突变体。")
    sheets = _build_key_mutant_export_sheets(mutants)
    content = build_xlsx_workbook(sheets)
    return Response(
        content=content,
        media_type="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet",
        headers={"Content-Disposition": 'attachment; filename="key_mutants_export.xlsx"'}
    )

@app.get("/api/key-mutants/xlsx-template")
def download_key_mutant_xlsx_template():
    sheets = [(
        "示例酶库",
        [
            ["id", "template", "type", "mutations", "aa_sequence"],
            ["SYNTHETIC_MUTANT_1", "SYNTHETIC_DEMO_AA", "aa", "K2R(CGC); G4W(TGG)", "MKPGFK"],
            ["SYNTHETIC_MUTANT_2", "SYNTHETIC_DEMO_DNA", "dna", "A2V(GTT)", "MAA"],
        ]
    )]
    content = build_xlsx_workbook(sheets)
    return Response(
        content=content,
        media_type="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet",
        headers={"Content-Disposition": 'attachment; filename="key_mutants_import_template.xlsx"'}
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
    invalid_chars = "".join(sorted(set(dna_seq) - DNA_SEARCH_ALPHABET))
    if invalid_chars:
        raise ValueError(f"序列含有非 DNA 字符: {invalid_chars}")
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

    if not current_test_dna:
        return {"file_name": file_name, "error": "待测序列为空，无法进行比对。"}

    invalid_test_chars = "".join(sorted(set(current_test_dna) - DNA_SEARCH_ALPHABET))
    if invalid_test_chars:
        return {
            "file_name": file_name,
            "error": f"待测序列不是有效的 DNA 序列，含有非 DNA 字符: {invalid_test_chars}。AA 查询请使用“快速比对”。"
        }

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

    skipped_templates = 0
    attempted_templates = 0
    for template in templates_to_try:
        wt_clean = clean_sequence(template["seq"])
        if not wt_clean:
            skipped_templates += 1
            print(f"[!] 跳过空模板 {template.get('name', '<unnamed>')}")
            continue
        if not template["is_aa"]:
            invalid_wt_chars = "".join(sorted(set(wt_clean) - DNA_SEARCH_ALPHABET))
            if invalid_wt_chars:
                skipped_templates += 1
                print(
                    f"[!] 跳过无效 DNA 模板 {template.get('name', '<unnamed>')}: "
                    f"含有非 DNA 字符 {invalid_wt_chars}"
                )
                continue
        attempted_templates += 1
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
                    current_result["nt_strand"] = "+" if orientation == "forward" else "-"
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
            if current_result.get("nt_data"):
                frame_label = str(current_result.get("best_frame", ""))
                frame_index = 0
                best_sign = ""
                if len(frame_label) == 2 and frame_label[0] in "+-" and frame_label[1] in "123":
                    best_sign = frame_label[0]
                    frame_index = int(frame_label[1]) - 1
                nt_strand = current_result.get("nt_strand", "+")
                if best_sign and best_sign != nt_strand:
                    current_result["nt_frame_offset"] = (len(current_test_dna) - frame_index) % 3
                else:
                    current_result["nt_frame_offset"] = frame_index

        if is_auto_mode and current_identity < AUTO_ALIGN_IDENTITY_THRESHOLD:
            continue

        if current_max_score > best_item_score:
            best_item_score = current_max_score
            best_item_identity = current_identity
            best_item_template_result = current_result

    if best_item_template_result is None:
        if is_auto_mode:
            if attempted_templates == 0:
                return {
                    "file_name": file_name,
                    "template_name": "匹配失败",
                    "error": "所选酶库内没有有效的 DNA/AA 模板，请检查模板类型标记和序列内容。"
                }
            return {
                "file_name": file_name,
                "template_name": "匹配失败",
                "error": "相似度过低 (一致度不足 70%)，非同源序列。请核实文件或手动指定模板。"
            }
        if skipped_templates:
            return {
                "file_name": file_name,
                "template_name": manual_wt_name or "",
                "error": "指定模板不是有效的 DNA 序列（类型标记有误或含有非 DNA 字符），无法进行比对。"
            }
        return {
            "file_name": file_name,
            "template_name": manual_wt_name or "",
            "error": "未能完成指定模板的比对。"
        }
    return best_item_template_result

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

PLASMID_START_CODONS = {"ATG", "GTG", "TTG"}
PLASMID_STOP_CODONS = {"TAA", "TAG", "TGA"}
PLASMID_BASE_COMPLEMENT = {
    "A": "T", "T": "A", "U": "A", "C": "G", "G": "C",
    "R": "Y", "Y": "R", "S": "S", "W": "W", "K": "M", "M": "K",
    "B": "V", "V": "B", "D": "H", "H": "D", "N": "N"
}
_FEATURE_LIBRARY_CACHE = None
PLASMID_TYPE_PROFILES = {
    "pet22b": {
        "label": "pET-22b(+)",
        "allowed_names": {
            "T7 promoter", "lac operator", "T7 terminator", "lacI",
            "lacI promoter", "rop", "AmpR", "AmpR promoter",
            "pBR322 ori", "f1/M13 ori", "6xHis"
        }
    }
}

def reverse_complement_seq(sequence: str) -> str:
    return "".join(
        PLASMID_BASE_COMPLEMENT.get(base, "N")
        for base in reversed(sequence.upper())
    )

def normalize_plasmid_topology(topology: Optional[str]) -> str:
    value = (topology or "circular").strip().lower()
    if value not in {"circular", "linear"}:
        raise HTTPException(status_code=400, detail="拓扑结构必须是 circular 或 linear。")
    return value

def normalize_plasmid_dna(sequence: str) -> str:
    cleaned = clean_sequence(sequence or "").replace("U", "T")
    if not cleaned:
        raise HTTPException(status_code=400, detail="质粒序列为空。")
    invalid = "".join(sorted(set(cleaned) - DNA_SEARCH_ALPHABET))
    if invalid:
        raise HTTPException(status_code=400, detail=f"质粒序列含有非 DNA 字符: {invalid}")
    return cleaned

def circular_slice(sequence: str, start: int, length: int) -> str:
    if length <= 0:
        return ""
    total = len(sequence)
    if total == 0:
        return ""
    start %= total
    if start + length <= total:
        return sequence[start:start + length]
    extended = sequence + sequence
    return extended[start:start + length]

def load_feature_library() -> List[dict]:
    global _FEATURE_LIBRARY_CACHE
    if _FEATURE_LIBRARY_CACHE is None:
        try:
            with open(FEATURE_LIBRARY_FILE, "r", encoding="utf-8") as handle:
                data = json.load(handle)
            parts = data.get("parts", []) if isinstance(data, dict) else data
            _FEATURE_LIBRARY_CACHE = [
                part for part in parts
                if isinstance(part, dict) and part.get("name")
            ]
        except Exception as exc:
            print(f"[!] 读取质粒特征库失败: {exc}")
            _FEATURE_LIBRARY_CACHE = []
    return _FEATURE_LIBRARY_CACHE

def _hit_segments(start0: int, length: int, total: int, topology: str) -> List[dict]:
    if topology == "circular" and start0 + length > total:
        first_len = total - start0
        return [
            {"start": start0 + 1, "end": total},
            {"start": 1, "end": length - first_len}
        ]
    return [{"start": start0 + 1, "end": start0 + length}]

def _make_feature(part: dict, start0_forward: int, length: int, strand: str,
                  identity: float, method: str, total: int, topology: str) -> dict:
    start0_forward %= total
    segments = _hit_segments(start0_forward, length, total, topology)
    end_position = segments[-1]["end"] if segments else start0_forward + length
    hit = {
        "name": part.get("name", "未命名特征"),
        "type": part.get("type", "misc_feature"),
        "category": part.get("category", ""),
        "start": start0_forward + 1,
        "end": end_position,
        "strand": strand,
        "length": length,
        "identity": round(float(identity), 4),
        "match_method": method,
        "segments": segments,
        "detected": True,
        "accession": part.get("accession", ""),
        "location": part.get("location", ""),
        "note": part.get("note", "")
    }
    hit["_segment_of"] = part.get("segmentOf") or []
    hit["_overlap_part"] = part.get("overlapPart")
    return hit

def _find_dna_matches(part_seq: str, target_ext: str, total: int,
                      topology: str, max_mismatches: int) -> List[tuple]:
    part_len = len(part_seq)
    if part_len == 0 or part_len > total:
        return []
    found = {}
    if part_len < 30 or max_mismatches <= 0:
        position = target_ext.find(part_seq)
        while position != -1:
            if topology == "circular":
                if position < total:
                    found[position] = 0
            elif position + part_len <= total:
                found[position] = 0
            position = target_ext.find(part_seq, position + 1)
        return list(found.items())
    anchor_len = min(12, part_len)
    offsets = sorted({
        0,
        max(0, part_len // 4),
        max(0, part_len // 2),
        max(0, (3 * part_len) // 4),
        max(0, part_len - anchor_len)
    })
    candidates = set()
    for offset in offsets:
        anchor = part_seq[offset:offset + anchor_len]
        position = target_ext.find(anchor)
        while position != -1:
            candidate = position - offset
            if topology == "circular":
                if candidate < 0:
                    candidate += total
                if 0 <= candidate < total and candidate + part_len <= len(target_ext):
                    candidates.add(candidate)
            else:
                if 0 <= candidate and candidate + part_len <= total:
                    candidates.add(candidate)
            position = target_ext.find(anchor, position + 1)
    for candidate in candidates:
        segment = target_ext[candidate:candidate + part_len]
        if len(segment) < part_len:
            continue
        mismatches = sum(1 for left, right in zip(part_seq, segment) if left != right)
        if mismatches <= max_mismatches:
            found[candidate] = mismatches
    return list(found.items())

def _part_protein_sequence(part: dict) -> str:
    protein = str(part.get("protein") or "").strip().upper()
    if protein:
        return protein
    if part.get("type") != "CDS":
        return ""
    dna = str(part.get("sequence") or "").strip().upper()
    if len(dna) < 30 or len(dna) % 3 != 0:
        return ""
    try:
        translated = translate_dna(dna, 0).rstrip("*")
    except Exception:
        return ""
    if not translated or "*" in translated:
        return ""
    return translated

def _plasmid_frame_translations(sequence: str) -> List[tuple]:
    translations = []
    for strand, oriented in (("+", sequence), ("-", reverse_complement_seq(sequence))):
        for frame in range(3):
            codons = [
                oriented[index:index + 3]
                for index in range(frame, len(oriented) - 2, 3)
            ]
            if not codons:
                continue
            try:
                amino_acids = str(Seq("".join(codons)).translate())
            except Exception:
                amino_acids = "".join("X" for _ in codons)
            translations.append((strand, frame, amino_acids))
    return translations

def _segments_overlap_len(left: List[dict], right: List[dict]) -> int:
    overlap = 0
    for a in left:
        for b in right:
            start = max(a["start"], b["start"])
            end = min(a["end"], b["end"])
            if end >= start:
                overlap += end - start + 1
    return overlap

def detect_common_plasmid_features(sequence: str, topology: str,
                                    plasmid_type: str = "generic") -> List[dict]:
    total = len(sequence)
    parts = load_feature_library()
    profile = PLASMID_TYPE_PROFILES.get((plasmid_type or "generic").strip().lower())
    if profile:
        allowed_names = profile["allowed_names"]
        parts = [part for part in parts if part.get("name") in allowed_names]
    if not parts or total == 0:
        return []
    forward_ext = sequence + sequence if topology == "circular" else sequence
    reverse_seq = reverse_complement_seq(sequence)
    reverse_ext = reverse_seq + reverse_seq if topology == "circular" else reverse_seq
    frame_translations = _plasmid_frame_translations(sequence)
    raw_hits = []

    for part in parts:
        dna = str(part.get("sequence") or "").strip().upper()
        if dna and len(dna) <= total and all(base in "ACGT" for base in dna):
            max_mismatches = 0 if len(dna) < 30 else max(1, min(8, int(len(dna) * 0.03)))
            for oriented_ext, is_reverse in ((forward_ext, False), (reverse_ext, True)):
                for match_index, mismatches in _find_dna_matches(
                    dna, oriented_ext, total, topology, max_mismatches
                ):
                    length = len(dna)
                    if topology == "circular":
                        oriented_start = match_index % total
                    else:
                        oriented_start = match_index
                    if is_reverse:
                        if topology == "linear" and oriented_start + length > total:
                            continue
                        forward_start = (total - oriented_start - length) % total
                    else:
                        forward_start = oriented_start % total
                    hit = _make_feature(
                        part, forward_start, length,
                        "-" if is_reverse else "+",
                        1.0 - mismatches / max(length, 1),
                        "dna", total, topology
                    )
                    hit["_length"] = length
                    raw_hits.append(hit)

        protein = _part_protein_sequence(part)
        if protein and len(protein) >= 5:
            for strand, frame, amino_acids in frame_translations:
                match_index = amino_acids.find(protein)
                while match_index != -1:
                    nt_start = frame + 3 * match_index
                    nt_length = 3 * len(protein)
                    if nt_start + nt_length <= total:
                        if strand == "+":
                            forward_start = nt_start
                        else:
                            forward_start = (total - nt_start - nt_length) % total
                        hit = _make_feature(
                            part, forward_start, nt_length, strand,
                            1.0, "protein", total, topology
                        )
                        hit["_length"] = nt_length
                        raw_hits.append(hit)
                    match_index = amino_acids.find(protein, match_index + 1)

    kept = []
    sorted_hits = sorted(
        raw_hits,
        key=lambda item: (-item.get("identity", 0), -item.get("_length", 0), item.get("start", 0))
    )
    for hit in sorted_hits:
        duplicate = False
        for existing in kept:
            if (
                existing["name"] == hit["name"]
                and existing["strand"] == hit["strand"]
                and existing["type"] == hit["type"]
            ):
                overlap = _segments_overlap_len(existing["segments"], hit["segments"])
                if overlap > 0.5 * min(existing["_length"], hit["_length"]):
                    duplicate = True
                    break
        if not duplicate:
            kept.append(hit)

    typed_kept = []
    for hit in kept:
        duplicate = False
        for existing in typed_kept:
            if existing["strand"] == hit["strand"] and existing["type"] == hit["type"]:
                overlap = _segments_overlap_len(existing["segments"], hit["segments"])
                if overlap > 0.5 * min(existing["_length"], hit["_length"]):
                    duplicate = True
                    break
        if not duplicate:
            typed_kept.append(hit)
    kept = typed_kept

    found_names = {(hit["name"], hit["strand"]) for hit in kept}
    suppressed = []
    for hit in kept:
        suppress = False
        for parent_name in hit.get("_segment_of") or []:
            for parent in kept:
                if parent["name"] == parent_name and parent["strand"] == hit["strand"]:
                    if _segments_overlap_len(parent["segments"], hit["segments"]) > 0:
                        suppress = True
                        break
            if suppress:
                break
        if not suppress:
            suppressed.append(hit)

    results = []
    for hit in sorted(suppressed, key=lambda item: (item["start"], item["name"])):
        clean = {key: value for key, value in hit.items() if not key.startswith("_")}
        results.append(clean)
    return results

@app.post("/api/plasmid-detect-features")
def plasmid_detect_features(payload: PlasmidFeatureDetectInput):
    sequence = normalize_plasmid_dna(payload.sequence)
    topology = normalize_plasmid_topology(payload.topology)
    features = detect_common_plasmid_features(
        sequence, topology, payload.plasmid_type or "generic"
    )
    return {"features": features, "count": len(features)}

def alignment_match_symbols(wt_aligned: str, test_aligned: str) -> str:
    symbols = []
    for wt_char, test_char in zip(wt_aligned, test_aligned):
        if wt_char == test_char and wt_char != "-":
            symbols.append("|")
        elif wt_char != "-" and test_char != "-":
            symbols.append(".")
        else:
            symbols.append(" ")
    return "".join(symbols)

def aligned_identity(wt_aligned: str, test_aligned: str) -> float:
    pairs = 0
    matches = 0
    for wt_char, test_char in zip(wt_aligned, test_aligned):
        if wt_char != "-" and test_char != "-":
            pairs += 1
            if wt_char == test_char:
                matches += 1
    return matches / pairs if pairs else 0.0

def oriented_interval_to_forward_start0(oriented_start0: int, length: int,
                                        strand: str, total: int) -> int:
    if strand == "+":
        return oriented_start0 % total
    return (total - (oriented_start0 % total) - length) % total

def forward_coordinate_from_oriented(oriented_index: int, strand: str, total: int) -> int:
    if strand == "+":
        return (oriented_index % total) + 1
    return ((total - 1 - (oriented_index % total)) % total) + 1

def summarize_alignment_events(events: List[dict], unit: str) -> dict:
    return {
        "unit": unit,
        "substitutions": sum(1 for event in events if event["type"] == "substitution"),
        "insertions": sum(1 for event in events if event["type"] == "insertion"),
        "deletions": sum(1 for event in events if event["type"] == "deletion"),
        "truncation_5": sum(1 for event in events if event["type"] == "truncation_5"),
        "truncation_3": sum(1 for event in events if event["type"] == "truncation_3"),
        "frameshift": (
            any(bool(event.get("frameshift")) for event in events)
            if unit == "bp" else None
        ),
        "indel_bp": (
            sum(
                event.get("length", 0)
                for event in events
                if event["type"] in {"insertion", "deletion", "truncation_5", "truncation_3"}
            )
            if unit == "bp" else None
        )
    }

def analyze_nt_alignment_events(wt_aligned: str, test_aligned: str, template_length: int,
                                strand: str, oriented_match_start: Optional[int],
                                total_length: int, topology: str) -> List[dict]:
    events = []
    template_pos = 0
    test_offset = 0
    index = 0
    total_columns = min(len(wt_aligned), len(test_aligned))

    while index < total_columns:
        wt_char = wt_aligned[index]
        test_char = test_aligned[index]
        if wt_char == "-" and test_char == "-":
            index += 1
            continue
        if wt_char != "-" and test_char != "-":
            if wt_char != test_char:
                position = template_pos + 1
                plasmid_position = None
                if oriented_match_start is not None:
                    plasmid_position = forward_coordinate_from_oriented(
                        oriented_match_start + test_offset, strand, total_length
                    )
                events.append({
                    "type": "substitution",
                    "position": position,
                    "wt": wt_char,
                    "mut": test_char,
                    "length": 1,
                    "plasmid_position": plasmid_position,
                    "description": f"第 {position} 位 {wt_char}→{test_char}"
                })
            template_pos += 1
            test_offset += 1
            index += 1
            continue
        if wt_char == "-" and test_char != "-":
            sequence = []
            while (
                index < total_columns
                and wt_aligned[index] == "-"
                and test_aligned[index] != "-"
            ):
                sequence.append(test_aligned[index])
                index += 1
            length = len(sequence)
            plasmid_start = None
            plasmid_end = None
            if oriented_match_start is not None:
                oriented_start = oriented_match_start + test_offset
                forward_start0 = oriented_interval_to_forward_start0(
                    oriented_start, length, strand, total_length
                )
                segments = _hit_segments(forward_start0, length, total_length, topology)
                if segments:
                    plasmid_start = segments[0]["start"]
                    plasmid_end = segments[-1]["end"]
            events.append({
                "type": "insertion",
                "position": template_pos,
                "length": length,
                "sequence": "".join(sequence),
                "plasmid_start": plasmid_start,
                "plasmid_end": plasmid_end,
                "frameshift": length % 3 != 0,
                "description": f"插入 {length} bp"
            })
            test_offset += length
            continue
        if wt_char != "-" and test_char == "-":
            sequence = []
            start_position = template_pos + 1
            while (
                index < total_columns
                and wt_aligned[index] != "-"
                and test_aligned[index] == "-"
            ):
                sequence.append(wt_aligned[index])
                index += 1
            length = len(sequence)
            end_position = template_pos + length
            if start_position == 1 and end_position == template_length:
                event_type = "truncation_5"
                description = f"模板区域全部缺失（{length} bp）"
            elif start_position == 1:
                event_type = "truncation_5"
                description = f"5' 端缺失 {length} bp"
            elif end_position == template_length:
                event_type = "truncation_3"
                description = f"3' 端缺失 {length} bp"
            else:
                event_type = "deletion"
                description = f"缺失 {length} bp"
            plasmid_position = None
            if oriented_match_start is not None:
                plasmid_position = forward_coordinate_from_oriented(
                    oriented_match_start + test_offset, strand, total_length
                )
            events.append({
                "type": event_type,
                "position": start_position,
                "end_position": end_position,
                "length": length,
                "sequence": "".join(sequence),
                "plasmid_position": plasmid_position,
                "frameshift": event_type == "deletion" and length % 3 != 0,
                "description": description
            })
            template_pos += length
            continue
        index += 1
    return events

def analyze_aa_alignment_events(wt_aligned: str, test_aligned: str,
                                template_length: int, frame: Optional[int] = None,
                                subject_start_aa: int = 0, strand: str = "+",
                                total_length: int = 0,
                                topology: str = "circular") -> List[dict]:
    events = []
    template_pos = 0
    subject_offset = 0
    index = 0
    total_columns = min(len(wt_aligned), len(test_aligned))

    def aa_nt_index(subject_index: int) -> Optional[int]:
        if frame is None:
            return None
        return frame + 3 * (subject_start_aa + subject_index)

    while index < total_columns:
        wt_char = wt_aligned[index]
        test_char = test_aligned[index]
        if wt_char == "-" and test_char == "-":
            index += 1
            continue
        if wt_char != "-" and test_char != "-":
            if wt_char != test_char:
                position = template_pos + 1
                plasmid_position = None
                oriented_nt = aa_nt_index(subject_offset)
                if oriented_nt is not None:
                    plasmid_position = forward_coordinate_from_oriented(
                        oriented_nt, strand, total_length
                    )
                events.append({
                    "type": "substitution",
                    "position": position,
                    "wt": wt_char,
                    "mut": test_char,
                    "length": 1,
                    "unit": "aa",
                    "plasmid_position": plasmid_position,
                    "description": f"第 {position} 位 {wt_char}→{test_char}"
                })
            template_pos += 1
            subject_offset += 1
            index += 1
            continue
        if wt_char == "-" and test_char != "-":
            sequence = []
            while (
                index < total_columns
                and wt_aligned[index] == "-"
                and test_aligned[index] != "-"
            ):
                sequence.append(test_aligned[index])
                index += 1
            length = len(sequence)
            plasmid_start = None
            plasmid_end = None
            oriented_nt = aa_nt_index(subject_offset)
            if oriented_nt is not None:
                nt_length = 3 * length
                forward_start0 = oriented_interval_to_forward_start0(
                    oriented_nt, nt_length, strand, total_length
                )
                segments = _hit_segments(
                    forward_start0, nt_length, total_length, topology
                )
                if segments:
                    plasmid_start = segments[0]["start"]
                    plasmid_end = segments[-1]["end"]
            events.append({
                "type": "insertion",
                "position": template_pos,
                "length": length,
                "sequence": "".join(sequence),
                "unit": "aa",
                "plasmid_start": plasmid_start,
                "plasmid_end": plasmid_end,
                "frameshift": None,
                "description": f"插入 {length} 个氨基酸"
            })
            subject_offset += length
            continue
        if wt_char != "-" and test_char == "-":
            sequence = []
            start_position = template_pos + 1
            while (
                index < total_columns
                and wt_aligned[index] != "-"
                and test_aligned[index] == "-"
            ):
                sequence.append(wt_aligned[index])
                index += 1
            length = len(sequence)
            end_position = template_pos + length
            if start_position == 1 and end_position == template_length:
                event_type = "truncation_5"
                description = f"模板区域全部缺失（{length} aa）"
            elif start_position == 1:
                event_type = "truncation_5"
                description = f"5' 端缺失 {length} 个氨基酸"
            elif end_position == template_length:
                event_type = "truncation_3"
                description = f"3' 端缺失 {length} 个氨基酸"
            else:
                event_type = "deletion"
                description = f"缺失 {length} 个氨基酸"
            plasmid_position = None
            oriented_nt = aa_nt_index(subject_offset)
            if oriented_nt is not None:
                plasmid_position = forward_coordinate_from_oriented(
                    oriented_nt, strand, total_length
                )
            events.append({
                "type": event_type,
                "position": start_position,
                "end_position": end_position,
                "length": length,
                "sequence": "".join(sequence),
                "unit": "aa",
                "plasmid_position": plasmid_position,
                "frameshift": None,
                "description": description
            })
            template_pos += length
            continue
        index += 1
    return events

def find_template_dna_counterpart(template_name: str) -> str:
    for item in load_db():
        if item.get("name") == template_name and not item.get("is_aa"):
            seq = clean_sequence(item.get("seq", ""))
            if seq:
                return seq
    return ""

def align_dna_template_to_plasmid(sequence: str, topology: str, template_dna: str) -> dict:
    total = len(sequence)
    forward_seq = sequence
    reverse_seq = reverse_complement_seq(sequence)
    forward_target = forward_seq + forward_seq if topology == "circular" else forward_seq
    reverse_target = reverse_seq + reverse_seq if topology == "circular" else reverse_seq
    orient = PairwiseAligner()
    orient.mode = "local"
    orient.match_score = 2
    orient.mismatch_score = -2
    orient.open_gap_score = -4
    orient.extend_gap_score = -1

    best = None
    for strand, target in (("+", forward_target), ("-", reverse_target)):
        alignment = orient.align(template_dna, target)[0]
        score = float(alignment.score)
        if best is None or score > best["score"]:
            coordinates = alignment.coordinates
            best = {
                "strand": strand,
                "score": score,
                "alignment": alignment,
                "t_start": int(coordinates[0][0]),
                "t_end": int(coordinates[0][-1]),
                "s_start": int(coordinates[1][0]),
                "s_end": int(coordinates[1][-1])
            }

    if best is None:
        raise HTTPException(status_code=400, detail="未能在质粒序列中比对到该 DNA 模板。")

    alignment = best["alignment"]
    t_start = best["t_start"]
    t_end = best["t_end"]
    s_start = best["s_start"]
    s_end = best["s_end"]
    strand = best["strand"]
    aligned_wt_segment = str(alignment[0])
    aligned_test_segment = str(alignment[1])
    wt_aligned = template_dna[:t_start] + aligned_wt_segment + template_dna[t_end:]
    test_aligned = (
        "-" * t_start + aligned_test_segment + "-" * (len(template_dna) - t_end)
    )
    match_symbols = alignment_match_symbols(wt_aligned, test_aligned)
    identity = aligned_identity(wt_aligned, test_aligned)
    covered_template_bases = t_end - t_start
    coverage_template = covered_template_bases / len(template_dna) if template_dna else 0.0

    oriented_start = s_start % total if topology == "circular" else s_start
    subject_span = s_end - s_start
    forward_start0 = oriented_interval_to_forward_start0(
        oriented_start, subject_span, strand, total
    )
    segments = _hit_segments(forward_start0, subject_span, total, topology)
    match_start = forward_start0 + 1
    match_end = segments[-1]["end"] if segments else forward_start0 + subject_span

    events = analyze_nt_alignment_events(
        wt_aligned, test_aligned, len(template_dna),
        strand, oriented_start, total, topology
    )
    summary = summarize_alignment_events(events, "bp")

    test_bases = aligned_test_segment.replace("-", "")
    test_nt_full = (
        "N" * t_start + test_bases + "N" * max(len(template_dna) - t_end, 0)
    )
    wt_aa = translate_dna(template_dna, 0)
    test_aa = translate_dna(test_nt_full, 0)
    aa_wt_aligned, aa_match_symbols, aa_test_aligned, _ = do_alignment(
        wt_aa, test_aa, is_aa=True
    )
    aa_mutations = extract_mutations(aa_wt_aligned, aa_test_aligned)

    candidate_id = "dna_match"
    candidate = {
        "id": candidate_id,
        "start": match_start,
        "end": match_end,
        "strand": strand,
        "frame": f"{strand}1",
        "length_nt": subject_span,
        "length_aa": len(wt_aa),
        "start_codon": template_dna[:3],
        "stop_codon": template_dna[-3:],
        "complete": coverage_template >= 0.999,
        "score": round(best["score"], 2),
        "identity": round(identity, 4),
        "coverage_template": round(coverage_template, 4)
    }
    return {
        "method": "dna_alignment",
        "candidates": [candidate],
        "selected_candidate_id": candidate_id,
        "match": {
            "start": match_start,
            "end": match_end,
            "strand": strand,
            "frame": candidate["frame"],
            "length_nt": subject_span,
            "identity": round(identity, 4),
            "coverage_template": round(coverage_template, 4),
            "score": round(best["score"], 2),
            "segments": segments
        },
        "nt_alignment": {
            "wt_aligned": wt_aligned,
            "test_aligned": test_aligned,
            "match_symbols": match_symbols,
            "test_frame_offset": (3 - (t_start % 3)) % 3
        },
        "aa_alignment": {
            "wt_aligned": aa_wt_aligned,
            "test_aligned": aa_test_aligned,
            "match_symbols": aa_match_symbols,
            "mutations": aa_mutations
        },
        "events": events,
        "summary": summary,
        "notes": []
    }

def align_aa_template_to_plasmid(sequence: str, topology: str, template_aa: str,
                                 preferred_candidate_id: Optional[str] = None) -> dict:
    total = len(sequence)
    aligner = PairwiseAligner()
    aligner.mode = "local"
    aligner.match_score = 3
    aligner.mismatch_score = -1
    aligner.open_gap_score = -5
    aligner.extend_gap_score = -0.5

    raw_candidates = []
    for strand, oriented in (("+", sequence), ("-", reverse_complement_seq(sequence))):
        oriented_ext = oriented + oriented if topology == "circular" else oriented
        for frame in range(3):
            target_seq = oriented_ext[frame:]
            codon_length = (len(target_seq) // 3) * 3
            if codon_length < 3:
                continue
            try:
                translated = str(Seq(target_seq[:codon_length]).translate())
            except Exception:
                continue
            if not translated:
                continue
            alignment = aligner.align(template_aa, translated)[0]
            score = float(alignment.score)
            if score <= 0:
                continue
            coordinates = alignment.coordinates
            t_start = int(coordinates[0][0])
            t_end = int(coordinates[0][-1])
            s_start = int(coordinates[1][0])
            s_end = int(coordinates[1][-1])
            aligned_wt_segment = str(alignment[0])
            aligned_test_segment = str(alignment[1])
            wt_aligned = template_aa[:t_start] + aligned_wt_segment + template_aa[t_end:]
            test_aligned = (
                "-" * t_start + aligned_test_segment + "-" * (len(template_aa) - t_end)
            )
            match_symbols = alignment_match_symbols(wt_aligned, test_aligned)
            identity = aligned_identity(wt_aligned, test_aligned)
            coverage_template = (t_end - t_start) / len(template_aa) if template_aa else 0.0

            oriented_start_nt = frame + 3 * s_start
            if topology == "circular" and oriented_start_nt >= total:
                continue
            if topology == "linear" and oriented_start_nt + 3 * (s_end - s_start) > total:
                continue
            oriented_span_nt = 3 * (s_end - s_start)
            if oriented_span_nt <= 0:
                continue
            forward_start0 = oriented_interval_to_forward_start0(
                oriented_start_nt, oriented_span_nt, strand, total
            )
            segments = _hit_segments(forward_start0, oriented_span_nt, total, topology)
            match_start = forward_start0 + 1
            match_end = segments[-1]["end"] if segments else forward_start0 + oriented_span_nt
            start_codon = oriented_ext[oriented_start_nt:oriented_start_nt + 3]
            if start_codon not in PLASMID_START_CODONS:
                start_codon = ""
            events = analyze_aa_alignment_events(
                wt_aligned, test_aligned, len(template_aa),
                frame=frame, subject_start_aa=s_start, strand=strand,
                total_length=total, topology=topology
            )
            summary = summarize_alignment_events(events, "aa")
            aa_mutations = extract_mutations(wt_aligned, test_aligned)
            frame_label = f"{strand}{frame + 1}"
            raw_candidates.append({
                "id": "",
                "start": match_start,
                "end": match_end,
                "strand": strand,
                "frame": frame_label,
                "length_nt": oriented_span_nt,
                "length_aa": s_end - s_start,
                "start_codon": start_codon,
                "stop_codon": "",
                "complete": coverage_template >= 0.999,
                "score": round(score, 2),
                "identity": round(identity, 4),
                "coverage_template": round(coverage_template, 4),
                "segments": segments,
                "_aa_alignment": {
                    "wt_aligned": wt_aligned,
                    "test_aligned": test_aligned,
                    "match_symbols": match_symbols,
                    "mutations": aa_mutations
                },
                "_events": events,
                "_summary": summary
            })

    if not raw_candidates:
        raise HTTPException(status_code=400, detail="未能在质粒序列中比对到该氨基酸模板。")

    raw_candidates.sort(
        key=lambda item: (-item["score"], -item["identity"], item["start"])
    )
    if len(raw_candidates) > 12:
        raw_candidates = raw_candidates[:12]
    for index, candidate in enumerate(raw_candidates, 1):
        candidate["id"] = f"orf_match_{index}"

    selected = raw_candidates[0]
    if preferred_candidate_id:
        preferred = next(
            (item for item in raw_candidates if item["id"] == preferred_candidate_id),
            None
        )
        if preferred is not None:
            selected = preferred

    candidates_public = [
        {key: value for key, value in candidate.items() if not key.startswith("_")}
        for candidate in raw_candidates
    ]
    return {
        "method": "aa_orf_alignment",
        "candidates": candidates_public,
        "selected_candidate_id": selected["id"],
        "match": {
            "start": selected["start"],
            "end": selected["end"],
            "strand": selected["strand"],
            "frame": selected["frame"],
            "length_nt": selected["length_nt"],
            "length_aa": selected["length_aa"],
            "identity": selected["identity"],
            "coverage_template": selected["coverage_template"],
            "score": selected["score"],
            "segments": selected["segments"]
        },
        "nt_alignment": None,
        "aa_alignment": selected["_aa_alignment"],
        "events": selected["_events"],
        "summary": selected["_summary"],
        "notes": []
    }

def compare_template_to_plasmid(sequence: str, topology: str, template: dict,
                                preferred_candidate_id: Optional[str] = None) -> dict:
    template_seq = clean_sequence(template.get("seq", ""))
    if not template_seq:
        raise HTTPException(status_code=400, detail="模板序列为空。")
    template_name = template.get("name", "未命名模板")
    is_aa = bool(template.get("is_aa"))
    if not is_aa:
        result = align_dna_template_to_plasmid(sequence, topology, template_seq)
    else:
        result = align_aa_template_to_plasmid(
            sequence, topology, template_seq, preferred_candidate_id
        )
        dna_reference = find_template_dna_counterpart(template_name)
        if dna_reference:
            dna_result = align_dna_template_to_plasmid(sequence, topology, dna_reference)
            result["method"] = "aa_with_dna_reference"
            result["nt_alignment"] = dna_result["nt_alignment"]
            result["events"] = dna_result["events"]
            result["summary"] = dna_result["summary"]
            result["notes"].append(
                "检测到同名 DNA 模板，核苷酸级结构变异结果来自 DNA 模板比对。"
            )
        else:
            result["nt_alignment"] = None
            result["notes"].append(
                "当前酶库没有同名 DNA 模板，仅提供氨基酸层面比对结果；移码等核苷酸级结构变异需结合 DNA 模板或参考序列确认。"
            )
    result["template"] = {
        "name": template_name,
        "category": template.get("category", "默认酶库"),
        "is_aa": is_aa
    }
    return result

@app.post("/api/plasmid-compare")
def plasmid_compare(payload: PlasmidCompareInput):
    sequence = normalize_plasmid_dna(payload.sequence)
    topology = normalize_plasmid_topology(payload.topology)
    return compare_template_to_plasmid(
        sequence,
        topology,
        payload.template.model_dump(),
        payload.preferred_candidate_id
    )

def _xml_local_name(tag: str) -> str:
    return tag.rsplit("}", 1)[-1] if "}" in tag else tag

def _excel_column_name(index: int) -> str:
    name = ""
    while index > 0:
        index, remainder = divmod(index - 1, 26)
        name = chr(65 + remainder) + name
    return name

def _excel_column_index(reference: str) -> int:
    letters = ""
    for char in str(reference):
        if char.isalpha():
            letters += char
        else:
            break
    index = 0
    for char in letters.upper():
        index = index * 26 + (ord(char) - 64)
    return index

def _sanitize_sheet_name(name: str, used: set) -> str:
    base = "".join(
        char for char in str(name or "Sheet")
        if char not in "[]:*?/\\"
    ).strip("'") or "Sheet"
    base = base[:31]
    candidate = base
    counter = 2
    while candidate.lower() in used:
        suffix = f"_{counter}"
        candidate = base[:max(1, 31 - len(suffix))] + suffix
        counter += 1
    used.add(candidate.lower())
    return candidate

def _build_worksheet_xml(rows: List[List[str]]) -> str:
    lines = [
        '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>',
        '<worksheet xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main"><sheetData>'
    ]
    for row_index, row in enumerate(rows or [], 1):
        cells = []
        for column_index, value in enumerate(row, 1):
            if value is None or value == "":
                continue
            ref = f"{_excel_column_name(column_index)}{row_index}"
            text = xml_escape(str(value))
            cells.append(
                f'<c r="{ref}" t="inlineStr"><is><t xml:space="preserve">{text}</t></is></c>'
            )
        if cells:
            lines.append(f'<row r="{row_index}">{"".join(cells)}</row>')
    lines.append("</sheetData></worksheet>")
    return "".join(lines)

def build_xlsx_workbook(sheets: List[tuple]) -> bytes:
    prepared = []
    used_names = set()
    for name, rows in sheets or []:
        prepared.append((_sanitize_sheet_name(name, used_names), rows or []))
    if not prepared:
        prepared = [("Sheet1", [])]

    content_overrides = [
        '<Override PartName="/xl/workbook.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet.main+xml"/>',
        '<Override PartName="/xl/styles.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.styles+xml"/>'
    ]
    sheet_entries = []
    rel_entries = []
    for index, (sheet_name, _rows) in enumerate(prepared, 1):
        content_overrides.append(
            f'<Override PartName="/xl/worksheets/sheet{index}.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.worksheet+xml"/>'
        )
        sheet_entries.append(
            f'<sheet name={xml_quoteattr(sheet_name)} sheetId="{index}" r:id="rId{index}"/>'
        )
        rel_entries.append(
            f'<Relationship Id="rId{index}" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/worksheet" Target="worksheets/sheet{index}.xml"/>'
        )
    rel_entries.append(
        f'<Relationship Id="rId{len(prepared) + 1}" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/styles" Target="styles.xml"/>'
    )

    content_types = (
        '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
        '<Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types">'
        '<Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/>'
        '<Default Extension="xml" ContentType="application/xml"/>'
        + "".join(content_overrides)
        + "</Types>"
    )
    root_rels = (
        '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
        '<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">'
        '<Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/officeDocument" Target="xl/workbook.xml"/>'
        "</Relationships>"
    )
    workbook = (
        '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
        '<workbook xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main" '
        'xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/relationships"><sheets>'
        + "".join(sheet_entries)
        + "</sheets></workbook>"
    )
    workbook_rels = (
        '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
        '<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">'
        + "".join(rel_entries)
        + "</Relationships>"
    )
    styles = (
        '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
        '<styleSheet xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main">'
        '<fonts count="1"><font><sz val="11"/><name val="Calibri"/></font></fonts>'
        '<fills count="2"><fill><patternFill patternType="none"/></fill>'
        '<fill><patternFill patternType="gray125"/></fill></fills>'
        '<borders count="1"><border><left/><right/><top/><bottom/><diagonal/></border></borders>'
        '<cellStyleXfs count="1"><xf numFmtId="0" fontId="0" fillId="0" borderId="0"/></cellStyleXfs>'
        '<cellXfs count="1"><xf numFmtId="0" fontId="0" fillId="0" borderId="0" xfId="0"/></cellXfs>'
        '<cellStyles count="1"><cellStyle name="Normal" xfId="0" builtinId="0"/></cellStyles>'
        "</styleSheet>"
    )

    buffer = io.BytesIO()
    with zipfile.ZipFile(buffer, "w", zipfile.ZIP_DEFLATED) as archive:
        archive.writestr("[Content_Types].xml", content_types)
        archive.writestr("_rels/.rels", root_rels)
        archive.writestr("xl/workbook.xml", workbook)
        archive.writestr("xl/_rels/workbook.xml.rels", workbook_rels)
        archive.writestr("xl/styles.xml", styles)
        for index, (_name, rows) in enumerate(prepared, 1):
            archive.writestr(
                f"xl/worksheets/sheet{index}.xml",
                _build_worksheet_xml(rows)
            )
    return buffer.getvalue()

def parse_xlsx_workbook(data: bytes) -> List[tuple]:
    try:
        archive = zipfile.ZipFile(io.BytesIO(data))
    except Exception as exc:
        raise ValueError("不是有效的 XLSX 文件。") from exc
    with archive:
        names = set(archive.namelist())
        shared_strings = []
        if "xl/sharedStrings.xml" in names:
            shared_root = ET.fromstring(archive.read("xl/sharedStrings.xml"))
            for node in shared_root:
                if _xml_local_name(node.tag) == "si":
                    shared_strings.append(
                        "".join(
                            item.text or ""
                            for item in node.iter()
                            if _xml_local_name(item.tag) == "t"
                        )
                    )
        rels = {}
        rels_path = "xl/_rels/workbook.xml.rels"
        if rels_path in names:
            rels_root = ET.fromstring(archive.read(rels_path))
            for rel in rels_root:
                if _xml_local_name(rel.tag) != "Relationship":
                    continue
                rel_id = rel.attrib.get("Id", "")
                target = rel.attrib.get("Target", "")
                if not rel_id or not target:
                    continue
                if target.startswith("/"):
                    full_path = target.lstrip("/")
                else:
                    full_path = posixpath.normpath(posixpath.join("xl", target))
                rels[rel_id] = full_path
        if "xl/workbook.xml" not in names:
            raise ValueError("XLSX 中缺少 workbook.xml。")
        workbook_root = ET.fromstring(archive.read("xl/workbook.xml"))
        sheet_refs = []
        for node in workbook_root.iter():
            if _xml_local_name(node.tag) != "sheet":
                continue
            sheet_name = node.attrib.get("name", "Sheet")
            rel_id = ""
            for key, value in node.attrib.items():
                if key.endswith("}id") or key == "id":
                    rel_id = value
                    break
            target_path = rels.get(rel_id)
            if target_path and target_path in names:
                sheet_refs.append((sheet_name, target_path))
        if not sheet_refs:
            for name in sorted(
                item for item in names
                if item.startswith("xl/worksheets/sheet") and item.endswith(".xml")
            ):
                sheet_refs.append((posixpath.splitext(posixpath.basename(name))[0], name))
        results = []
        for sheet_name, path in sheet_refs:
            sheet_root = ET.fromstring(archive.read(path))
            rows = []
            for row_node in sheet_root.iter():
                if _xml_local_name(row_node.tag) != "row":
                    continue
                cells = {}
                max_column = 0
                for cell in row_node:
                    if _xml_local_name(cell.tag) != "c":
                        continue
                    ref = cell.attrib.get("r", "")
                    column = _excel_column_index(ref) if ref else max_column + 1
                    if column <= 0:
                        column = max_column + 1
                    cell_type = cell.attrib.get("t", "")
                    value = ""
                    if cell_type == "inlineStr":
                        value = "".join(
                            item.text or ""
                            for item in cell.iter()
                            if _xml_local_name(item.tag) == "t"
                        )
                    elif cell_type == "s":
                        value_node = next(
                            (item for item in cell if _xml_local_name(item.tag) == "v"),
                            None
                        )
                        try:
                            value = shared_strings[int((value_node.text or "0").strip())]
                        except Exception:
                            value = ""
                    else:
                        value_node = next(
                            (item for item in cell if _xml_local_name(item.tag) == "v"),
                            None
                        )
                        if value_node is not None and value_node.text is not None:
                            value = value_node.text
                        elif any(_xml_local_name(item.tag) == "is" for item in cell):
                            value = "".join(
                                item.text or ""
                                for item in cell.iter()
                                if _xml_local_name(item.tag) == "t"
                            )
                    cells[column - 1] = value
                    max_column = max(max_column, column)
                if max_column > 0:
                    rows.append([cells.get(index, "") for index in range(max_column)])
            results.append((sheet_name, rows))
        return results

def _build_template_export_sheets(templates: List[dict]) -> List[tuple]:
    grouped = {}
    for item in templates:
        category = str(item.get("category") or "默认酶库").strip() or "默认酶库"
        grouped.setdefault(category, []).append(item)
    sheets = []
    for category in sorted(grouped):
        rows = [["id", "type", "sequence"]]
        for item in sorted(
            grouped[category],
            key=lambda entry: (str(entry.get("name", "")), bool(entry.get("is_aa")))
        ):
            rows.append([
                str(item.get("name", "")),
                "aa" if item.get("is_aa") else "dna",
                str(item.get("seq", ""))
            ])
        sheets.append((category, rows))
    return sheets

@app.post("/api/templates/import-xlsx")
@with_db_lock
def import_templates_xlsx(payload: XlsxImportInput):
    try:
        raw_data = base64.b64decode(payload.content_base64, validate=True)
    except Exception as exc:
        raise HTTPException(status_code=400, detail="XLSX 内容无法解码。") from exc
    try:
        sheets = parse_xlsx_workbook(raw_data)
    except ValueError as exc:
        raise HTTPException(status_code=400, detail=str(exc)) from exc
    except Exception as exc:
        raise HTTPException(status_code=400, detail=f"无法解析 XLSX 文件: {exc}") from exc

    data = load_db()
    existing = {
        (str(item.get("name", "")), bool(item.get("is_aa")))
        for item in data
    }
    added_records = []
    skipped = []
    header_names = {"id", "name", "名称", "模板名称", "基因模板名称", "gene"}
    for sheet_name, rows in sheets:
        category = str(sheet_name or "默认酶库").strip() or "默认酶库"
        first_non_empty = True
        for row_index, row in enumerate(rows, 1):
            values = [str(cell).strip() if cell is not None else "" for cell in row]
            if not any(values):
                continue
            while len(values) < 3:
                values.append("")
            name, type_raw, sequence_raw = values[0], values[1], values[2]
            if (
                first_non_empty
                and name.lower() in header_names
                and (
                    "type" in type_raw.lower()
                    or "aa" in type_raw.lower()
                    or "dna" in type_raw.lower()
                    or "类型" in type_raw
                )
            ):
                first_non_empty = False
                continue
            first_non_empty = False
            if not name or not type_raw or not sequence_raw:
                skipped.append({
                    "sheet": category, "row": row_index,
                    "reason": "缺少 id、类型或序列"
                })
                continue
            type_key = type_raw.lower().replace(" ", "")
            if type_key in {"aa", "protein", "蛋白", "氨基酸"}:
                is_aa = True
            elif type_key in {"dna", "nt", "核酸", "核苷酸"}:
                is_aa = False
            else:
                skipped.append({
                    "sheet": category, "row": row_index,
                    "reason": f"无法识别序列类型: {type_raw}"
                })
                continue
            sequence = clean_sequence(sequence_raw)
            if not sequence:
                skipped.append({
                    "sheet": category, "row": row_index,
                    "reason": "序列为空"
                })
                continue
            if not is_aa:
                sequence = sequence.replace("U", "T")
                invalid_chars = "".join(sorted(set(sequence) - DNA_SEARCH_ALPHABET))
                if invalid_chars:
                    skipped.append({
                        "sheet": category, "row": row_index,
                        "reason": f"DNA 序列含有非法字符: {invalid_chars}"
                    })
                    continue
            identity = (name, is_aa)
            if identity in existing:
                skipped.append({
                    "sheet": category, "row": row_index,
                    "reason": "已存在同名同类型模板"
                })
                continue
            existing.add(identity)
            record = {
                "name": name,
                "seq": sequence,
                "is_aa": is_aa,
                "category": category
            }
            data.append(record)
            added_records.append(record)
    if added_records:
        if not save_db(data):
            return JSONResponse(
                status_code=500,
                content={
                    "status": "error",
                    "code": "template_write_failed",
                    "message": "写入模板库失败，可能是权限受限。"
                }
            )
    return {
        "status": "success",
        "added": len(added_records),
        "skipped": skipped,
        "categories": sorted({
            record["category"] for record in added_records
        })
    }

@app.get("/api/templates/export-xlsx")
def export_templates_xlsx(category: Optional[str] = None):
    templates = load_db()
    if category and category not in {"all", "__all__"}:
        templates = [
            item for item in templates
            if (item.get("category") or "默认酶库") == category
        ]
    if not templates:
        raise HTTPException(status_code=404, detail="没有可导出的模板。")
    sheets = _build_template_export_sheets(templates)
    content = build_xlsx_workbook(sheets)
    return Response(
        content=content,
        media_type="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet",
        headers={"Content-Disposition": 'attachment; filename="templates_export.xlsx"'}
    )

@app.get("/api/templates/xlsx-template")
def download_template_xlsx():
    sheets = [(
        "示例酶库",
        [
            ["id", "type", "sequence"],
            ["SYNTHETIC_DEMO_AA", "aa", "MAAAA"],
            ["SYNTHETIC_DEMO_DNA", "dna", "ATGGCTGCTTAA"]
        ]
    )]
    content = build_xlsx_workbook(sheets)
    return Response(
        content=content,
        media_type="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet",
        headers={"Content-Disposition": 'attachment; filename="templates_import_template.xlsx"'}
    )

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

# === Special P5R skin music library: local audio folder auto-playlist ===
def _music_track_id(relative_path: str) -> str:
    return hashlib.sha1(relative_path.encode("utf-8")).hexdigest()[:16]

def scan_music_tracks() -> List[dict]:
    tracks = []
    if not os.path.isdir(MUSIC_DIR):
        return tracks
    for root, dirs, files in os.walk(MUSIC_DIR):
        dirs[:] = sorted(d for d in dirs if not d.startswith("."))
        for filename in sorted(files):
            if filename.startswith("."):
                continue
            ext = os.path.splitext(filename)[1].lower()
            if ext not in AUDIO_MIME_TYPES:
                continue
            full_path = os.path.join(root, filename)
            if not os.path.isfile(full_path):
                continue
            relative_path = os.path.relpath(full_path, MUSIC_DIR).replace(os.sep, "/")
            folder = os.path.dirname(relative_path).replace(os.sep, "/")
            album = folder.split("/")[-1] if folder else "本地音乐"
            stem = os.path.splitext(filename)[0]
            match = re.match(r"^(\d{1,3})[\s._\-]+(.+)$", stem)
            track_no = int(match.group(1)) if match else None
            title = (match.group(2) if match else stem).strip() or stem
            disc_match = re.search(r"(?:disc|cd|disk)\s*0*(\d+)", album, re.IGNORECASE)
            disc_no = int(disc_match.group(1)) if disc_match else None
            try:
                size = os.path.getsize(full_path)
                modified = int(os.path.getmtime(full_path))
            except OSError:
                size = 0
                modified = 0
            track_id = _music_track_id(relative_path)
            tracks.append({
                "id": track_id,
                "title": title,
                "filename": filename,
                "relative_path": relative_path,
                "album": album,
                "track_no": track_no,
                "disc_no": disc_no,
                "extension": ext.lstrip("."),
                "size": size,
                "mtime": modified,
                "url": f"/api/music/tracks/{track_id}",
            })
    def sort_key(track: dict):
        album_base = re.sub(r"\s*\[[^\]]*disc[^\]]*\]\s*", " ", track["album"], flags=re.IGNORECASE).strip().casefold()
        return (
            album_base,
            track["disc_no"] if track["disc_no"] is not None else 0,
            track["track_no"] if track["track_no"] is not None else 9999,
            track["filename"].casefold(),
        )
    tracks.sort(key=sort_key)
    return tracks

@app.get("/api/music/tracks")
def list_music_tracks():
    tracks = scan_music_tracks()
    return {"tracks": tracks, "total": len(tracks)}

@app.api_route("/api/music/tracks/{track_id}", methods=["GET", "HEAD"])
def stream_music_track(track_id: str, request: Request):
    track = next((item for item in scan_music_tracks() if item["id"] == track_id), None)
    if not track:
        raise HTTPException(status_code=404, detail="音乐不存在或已被移除")
    music_root = os.path.realpath(MUSIC_DIR)
    full_path = os.path.realpath(os.path.join(MUSIC_DIR, track["relative_path"]))
    try:
        inside = os.path.commonpath([music_root, full_path]) == music_root
    except ValueError:
        inside = False
    if not inside or not os.path.isfile(full_path):
        raise HTTPException(status_code=404, detail="音乐文件不可访问")
    media_type = AUDIO_MIME_TYPES.get(os.path.splitext(full_path)[1].lower(), "application/octet-stream")
    file_size = os.path.getsize(full_path)
    headers = {
        "Accept-Ranges": "bytes",
        "Cache-Control": "no-cache",
    }
    range_header = request.headers.get("range")
    if range_header:
        matched = re.fullmatch(r"bytes=(\d*)-(\d*)", range_header.strip())
        if not matched:
            return Response(status_code=416, headers={"Content-Range": f"bytes */{file_size}", "Accept-Ranges": "bytes"})
        start_text, end_text = matched.groups()
        if not start_text and not end_text:
            return Response(status_code=416, headers={"Content-Range": f"bytes */{file_size}", "Accept-Ranges": "bytes"})
        if not start_text:
            suffix = int(end_text)
            start = max(0, file_size - suffix)
            end = file_size - 1
        else:
            start = int(start_text)
            end = int(end_text) if end_text else file_size - 1
        if start >= file_size or start > end:
            return Response(status_code=416, headers={"Content-Range": f"bytes */{file_size}", "Accept-Ranges": "bytes"})
        end = min(end, file_size - 1)
        content_length = end - start + 1
        headers["Content-Range"] = f"bytes {start}-{end}/{file_size}"
        headers["Content-Length"] = str(content_length)
        if request.method == "HEAD":
            return Response(status_code=206, media_type=media_type, headers=headers)
        def iter_range():
            with open(full_path, "rb") as handle:
                handle.seek(start)
                remaining = content_length
                while remaining > 0:
                    chunk = handle.read(min(256 * 1024, remaining))
                    if not chunk:
                        break
                    remaining -= len(chunk)
                    yield chunk
        return StreamingResponse(iter_range(), status_code=206, media_type=media_type, headers=headers)
    headers["Content-Length"] = str(file_size)
    if request.method == "HEAD":
        return Response(status_code=200, media_type=media_type, headers=headers)
    def iter_full():
        with open(full_path, "rb") as handle:
            while True:
                chunk = handle.read(256 * 1024)
                if not chunk:
                    break
                yield chunk
    return StreamingResponse(iter_full(), status_code=200, media_type=media_type, headers=headers)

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
