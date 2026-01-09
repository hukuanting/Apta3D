"""
calculate_electric.py — 靜電位計算模組

使用 pdb2pqr 和 APBS 計算靜電位。
流程：PDB → PQR (pdb2pqr) → 靜電位 (APBS) → DX 檔案

輸出到: data/pretrain_graph/electric
"""

import os
import subprocess
import re
import logging
import sys
from pathlib import Path
from typing import Union, Optional

logger = logging.getLogger(__name__)

__all__ = ['calculate_electrostatics', 'process_pdb_file', 'process_directory']


def fix_pqr_file(file_path: Union[str, Path]):
    """清理 PQR 檔案格式問題
    
    修復常見的格式問題，例如負號與數字之間缺少空格
    
    Args:
        file_path: PQR 檔案路徑
    """
    if not os.path.exists(file_path):
        raise FileNotFoundError(f"File not found at {file_path}")
    try:
        with open(file_path, 'r') as f:
            lines = f.readlines()
        cleaned_lines = []
        for line in lines:
            if line.startswith(('ATOM', 'HETATM')):
                corrected_line = re.sub(r'(\d)-', r'\1 -', line.rstrip()) + '\n'
                cleaned_lines.append(corrected_line)
            elif line.strip() in ['TER', 'END', 'ENDMDL']:
                cleaned_lines.append(line)
        with open(file_path, 'w') as f:
            f.writelines(cleaned_lines)
        logger.debug(f"已修復 PQR 檔案: {file_path}")
    except Exception as e:
        raise RuntimeError(f"修復 PQR 檔案時發生錯誤 {file_path}: {e}")


def pdb_to_pqr(pdb_file: Union[str, Path], pqr_file: Union[str, Path]) -> bool:
    """將 PDB 檔案轉換為 PQR 格式
    
    Args:
        pdb_file: 輸入 PDB 檔案路徑
        pqr_file: 輸出 PQR 檔案路徑
        
    Returns:
        bool: 是否成功
    """
    try:
        command = [
            sys.executable, "-m", "pdb2pqr",
            "--ff=AMBER",
            "--nodebump",
            "--noopt",
            "--keep-chain",
            str(pdb_file),
            str(pqr_file)
        ]
        
        result = subprocess.run(
            command,
            capture_output=True,
            text=True,
            timeout=300  # 5 分鐘超時
        )
        
        if result.returncode != 0:
            logger.error(f"pdb2pqr 失敗: {result.stderr}")
            return False
        
        # 修復 PQR 檔案格式
        fix_pqr_file(pqr_file)
        logger.info(f"已生成 PQR: {pqr_file}")
        return True
        
    except subprocess.TimeoutExpired:
        logger.error(f"pdb2pqr 超時: {pdb_file}")
        return False
    except Exception as e:
        logger.error(f"pdb2pqr 錯誤: {e}")
        return False


def run_apbs(pqr_file: Union[str, Path], output_dir: Union[str, Path], apbs_exe: str, base_name: str) -> bool:
    """運行 APBS 計算靜電位
    
    Args:
        pqr_file: PQR 檔案路徑
        output_dir: 輸出目錄
        apbs_exe: APBS 執行檔路徑
        base_name: 基礎檔名（用於輸出）
        
    Returns:
        bool: 是否成功
    """
    try:
        output_dir = Path(output_dir)
        output_dir.mkdir(parents=True, exist_ok=True)
        
        # 生成 APBS 輸入檔案
        # 使用相對路徑指向 PQR 檔案
        pqr_rel_path = os.path.relpath(pqr_file, output_dir).replace('\\', '/')
        
        apbs_input_content = f"""read
mol pqr {pqr_rel_path}
end
elec
    mg-auto
    dime 33 33 33
    cglen 200 200 200
    fglen 150 150 150
    cgcent mol 1
    fgcent mol 1
    mol 1
    lpbe
    bcfl sdh
    pdie 2.0
    sdie 78.54
    chgm spl2
    srfm smol
    srad 1.4
    sdens 10.0
    temp 298.15
    calcenergy total
    calcforce no
    write pot dx {base_name}
end
quit
"""
        
        apbs_input_file = output_dir / f"apbs_{base_name}.in"
        with open(apbs_input_file, 'w') as f:
            f.write(apbs_input_content)
        
        # 運行 APBS
        command = [apbs_exe, str(apbs_input_file.name)]
        
        result = subprocess.run(
            command,
            cwd=str(output_dir),
            capture_output=True,
            text=True,
            timeout=600  # 10 分鐘超時
        )
        
        if result.returncode != 0:
            logger.error(f"APBS 失敗: {result.stderr}")
            return False
        
        # 檢查輸出檔案是否存在
        dx_file = output_dir / f"{base_name}.dx"
        if not dx_file.exists():
            logger.error(f"APBS 未生成輸出檔案: {dx_file}")
            return False
        
        logger.info(f"已生成靜電位檔案: {dx_file}")
        return True
        
    except subprocess.TimeoutExpired:
        logger.error(f"APBS 超時: {pqr_file}")
        return False
    except Exception as e:
        logger.error(f"APBS 錯誤: {e}")
        return False


def calculate_electrostatics(
    pdb_file: Union[str, Path],
    pqr_output_dir: Union[str, Path],
    electric_output_dir: Union[str, Path],
    apbs_exe: str
) -> bool:
    """計算靜電位（完整流程：PDB → PQR → 靜電位）
    
    Args:
        pdb_file: 輸入 PDB 檔案路徑
        pqr_output_dir: PQR 檔案輸出目錄
        electric_output_dir: 靜電位檔案輸出目錄
        apbs_exe: APBS 執行檔路徑
        
    Returns:
        bool: 是否成功
    """
    pdb_path = Path(pdb_file)
    base_name = pdb_path.stem
    
    # 確保輸出目錄存在
    pqr_output_dir = Path(pqr_output_dir)
    electric_output_dir = Path(electric_output_dir)
    pqr_output_dir.mkdir(parents=True, exist_ok=True)
    electric_output_dir.mkdir(parents=True, exist_ok=True)
    
    # 步驟 1: PDB → PQR
    pqr_file = pqr_output_dir / f"{base_name}.pqr"
    if not pqr_file.exists():
        if not pdb_to_pqr(pdb_file, pqr_file):
            return False
    else:
        logger.debug(f"PQR 檔案已存在，跳過: {pqr_file}")
    
    
    # 步驟 2: PQR → 靜電位 (APBS)
    dx_file = electric_output_dir / f"{base_name}.dx"
    if not dx_file.exists():
        if not run_apbs(pqr_file, electric_output_dir, apbs_exe, base_name):
            return False
    else:
        logger.debug(f"靜電位檔案已存在，跳過: {dx_file}")
    
    # 步驟 3: 映射電位到 PDB 原子 (DX -> PDB B-factor)
    # 這一步是為了讓 GraphBuilder 能方便讀取
    electric_pdb = electric_output_dir / f"{base_name}_electric.pdb"
    if not electric_pdb.exists():
        map_potential_to_pdb(dx_file, pdb_file, electric_pdb)
        
    return True


class DXParser:
    """簡單的 DX 檔案解析器"""
    def __init__(self, dx_file):
        self.origin = None
        self.delta = None
        self.counts = None
        self.data = None
        self._parse(dx_file)
        
    def _parse(self, dx_file):
        import numpy as np
        
        with open(dx_file, 'r') as f:
            lines = f.readlines()
            
        header_done = False
        data_values = []
        
        for line in lines:
            line = line.strip()
            if not line or line.startswith('#'):
                continue
                
            if line.startswith('object 1'):
                parts = line.split()
                self.counts = np.array([int(parts[5]), int(parts[6]), int(parts[7])])
            elif line.startswith('origin'):
                parts = line.split()
                self.origin = np.array([float(parts[1]), float(parts[2]), float(parts[3])])
            elif line.startswith('delta'):
                parts = line.split()
                if self.delta is None:
                    self.delta = np.zeros(3)
                # 假設 delta 是正交的 (orthogonal)
                if parts[2] == '0' and parts[3] == '0':
                    self.delta[0] = float(parts[1])
                elif parts[1] == '0' and parts[3] == '0':
                    self.delta[1] = float(parts[2])
                elif parts[1] == '0' and parts[2] == '0':
                    self.delta[2] = float(parts[3])
            elif line.startswith('object 3'):
                header_done = True
                continue
            elif header_done:
                if line.startswith('attribute') or line.startswith('component') or line.startswith('object'):
                    break
                # 讀取數據
                data_values.extend([float(x) for x in line.split()])
                
        self.data = np.array(data_values).reshape(self.counts)
        
    def interpolate(self, coord):
        """三線性插值獲取坐標處的電位"""
        import numpy as np
        
        # 轉換到網格坐標
        # Avoid divide by zero
        delta = self.delta + 1e-9 
        grid_pos = (coord - self.origin) / delta
        
        # 邊界檢查
        if np.any(grid_pos < 0) or np.any(grid_pos >= self.counts - 1):
            return 0.0
            
        x0, y0, z0 = np.floor(grid_pos).astype(int)
        xd, yd, zd = grid_pos - [x0, y0, z0]
        
        # 獲取 8 個鄰居的值
        c000 = self.data[x0, y0, z0]
        c100 = self.data[x0+1, y0, z0]
        c010 = self.data[x0, y0+1, z0]
        c001 = self.data[x0, y0, z0+1]
        c110 = self.data[x0+1, y0+1, z0]
        c101 = self.data[x0+1, y0, z0+1]
        c011 = self.data[x0, y0+1, z0+1]
        c111 = self.data[x0+1, y0+1, z0+1]
        
        # 插值
        c00 = c000 * (1 - xd) + c100 * xd
        c01 = c001 * (1 - xd) + c101 * xd
        c10 = c010 * (1 - xd) + c110 * xd
        c11 = c011 * (1 - xd) + c111 * xd
        
        c0 = c00 * (1 - yd) + c10 * yd
        c1 = c01 * (1 - yd) + c11 * yd
        
        c = c0 * (1 - zd) + c1 * zd
        
        return c


def map_potential_to_pdb(dx_file, pdb_file, output_pdb):
    """將 DX 電位映射到 PDB B-factor"""
    from Bio.PDB import PDBParser, PDBIO
    
    try:
        parser = PDBParser(QUIET=True)
        structure = parser.get_structure('protein', str(pdb_file))
        dx_parser = DXParser(dx_file)
        
        for atom in structure.get_atoms():
            pot = dx_parser.interpolate(atom.get_coord())
            atom.set_bfactor(pot)
            
        io = PDBIO()
        io.set_structure(structure)
        io.save(str(output_pdb))
        logger.info(f"已生成電位 PDB: {output_pdb}")
        
    except Exception as e:
        logger.error(f"映射電位失敗: {e}")


def process_pdb_file(
    pdb_file: Union[str, Path],
    pqr_output_dir: Union[str, Path],
    electric_output_dir: Union[str, Path],
    apbs_exe: str
) -> bool:
    """處理單個 PDB 檔案
    
    Args:
        pdb_file: 輸入 PDB 檔案路徑
        pqr_output_dir: PQR 檔案輸出目錄
        electric_output_dir: 靜電位檔案輸出目錄
        apbs_exe: APBS 執行檔路徑
        
    Returns:
        bool: 是否成功
    """
    try:
        return calculate_electrostatics(pdb_file, pqr_output_dir, electric_output_dir, apbs_exe)
    except Exception as e:
        logger.error(f"處理 {pdb_file} 時發生錯誤: {e}")
        return False


def process_directory(
    input_dir: Union[str, Path],
    pqr_output_dir: Union[str, Path],
    electric_output_dir: Union[str, Path],
    apbs_exe: str
) -> int:
    """批次處理目錄中的所有 PDB 檔案
    
    Args:
        input_dir: 輸入目錄
        pqr_output_dir: PQR 檔案輸出目錄
        electric_output_dir: 靜電位檔案輸出目錄
        apbs_exe: APBS 執行檔路徑
        
    Returns:
        int: 成功處理的檔案數量
    """
    input_path = Path(input_dir)
    # 同時查找 .pdb 和 .cif
    structure_files = sorted(list(input_path.glob('*.pdb')) + list(input_path.glob('*.cif')))
    
    if not structure_files:
        logger.warning(f"在 {input_dir} 中未找到 PDB 或 CIF 檔案")
        return 0
    
    success_count = 0
    for structure_file in structure_files:
        if process_pdb_file(structure_file, pqr_output_dir, electric_output_dir, apbs_exe):
            success_count += 1
    
    logger.info(f"完成: 成功處理 {success_count}/{len(structure_files)} 個檔案")
    return success_count


if __name__ == '__main__':
    import argparse
    
    logging.basicConfig(level=logging.INFO, format='%(levelname)s: %(message)s')
    
    parser = argparse.ArgumentParser(description='Calculate electrostatic potential using pdb2pqr and APBS')
    parser.add_argument('input', help='Input PDB file or directory')
    parser.add_argument('--pqr-dir', required=True, help='PQR output directory')
    parser.add_argument('--electric-dir', required=True, help='Electrostatic potential output directory')
    parser.add_argument('--apbs-exe', required=True, help='Path to APBS executable')
    parser.add_argument('--dir', action='store_true', help='Process directory instead of single file')
    
    args = parser.parse_args()
    
    if args.dir:
        process_directory(args.input, args.pqr_dir, args.electric_dir, args.apbs_exe)
    else:
        process_pdb_file(args.input, args.pqr_dir, args.electric_dir, args.apbs_exe)
