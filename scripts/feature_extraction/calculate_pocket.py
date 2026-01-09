"""
calculate_pocket.py — 蛋白質口袋檢測模組

使用 fpocket (Docker) 檢測蛋白質口袋。

輸出到: data/pretrain_graph/pocket
"""

import os
import subprocess
import shutil
import logging
from pathlib import Path
from typing import Union, Set
import pickle

logger = logging.getLogger(__name__)

__all__ = ['detect_pockets', 'process_pdb_file', 'process_directory']


def run_fpocket_docker(pdb_file: Union[str, Path], output_dir: Union[str, Path]) -> bool:
    """使用 Docker 運行 fpocket
    
    Args:
        pdb_file: 輸入 PDB 檔案路徑
        output_dir: 輸出目錄
        
    Returns:
        bool: 是否成功
    """
    try:
        pdb_path = Path(pdb_file).absolute()
        pdb_dir = pdb_path.parent
        pdb_name = pdb_path.name
        
        # 運行 fpocket Docker 容器
        command = [
            "docker", "run", "--rm",
            "-v", f"{pdb_dir}:/data",
            "fpocket/fpocket",
            "fpocket", "-f", f"/data/{pdb_name}"
        ]
        
        result = subprocess.run(
            command,
            capture_output=True,
            text=True,
            timeout=300  # 5 分鐘超時
        )
        
        if result.returncode != 0:
            logger.error(f"fpocket 失敗: {result.stderr}")
            return False
        
        # fpocket 會在輸入檔案所在目錄創建 <basename>_out 目錄
        base_name = pdb_path.stem
        fpocket_out = pdb_dir / f"{base_name}_out"
        
        if not fpocket_out.exists():
            logger.error(f"fpocket 未生成輸出目錄: {fpocket_out}")
            return False
        
        # 移動輸出到指定目錄
        output_path = Path(output_dir) / base_name
        if output_path.exists():
            shutil.rmtree(output_path)
        shutil.move(str(fpocket_out), str(output_path))
        
        logger.info(f"已生成口袋檢測結果: {output_path}")
        return True
        
    except subprocess.TimeoutExpired:
        logger.error(f"fpocket 超時: {pdb_file}")
        return False
    except Exception as e:
        logger.error(f"fpocket 錯誤: {e}")
        return False


def parse_pocket_atoms(pocket_dir: Union[str, Path]) -> Set[int]:
    """解析 fpocket 輸出，提取口袋原子序號
    
    Args:
        pocket_dir: fpocket 輸出目錄
        
    Returns:
        Set[int]: 口袋原子序號集合
    """
    pocket_atoms = set()
    
    try:
        pocket_path = Path(pocket_dir)
        
        # fpocket 會生成 pockets 目錄，其中包含各個口袋的 PDB 檔案
        pockets_dir = pocket_path / "pockets"
        if not pockets_dir.exists():
            logger.warning(f"未找到 pockets 目錄: {pockets_dir}")
            return pocket_atoms
        
        # 讀取所有口袋 PDB 檔案
        for pocket_pdb in pockets_dir.glob("pocket*.pdb"):
            with open(pocket_pdb, 'r') as f:
                for line in f:
                    if line.startswith(('ATOM', 'HETATM')):
                        try:
                            atom_serial = int(line[6:11].strip())
                            pocket_atoms.add(atom_serial)
                        except (ValueError, IndexError):
                            continue
        
        logger.info(f"識別到 {len(pocket_atoms)} 個口袋原子")
        return pocket_atoms
        
    except Exception as e:
        logger.error(f"解析口袋原子時發生錯誤: {e}")
        return pocket_atoms


def detect_pockets(pdb_file: Union[str, Path], output_dir: Union[str, Path]) -> bool:
    """檢測蛋白質口袋
    
    Args:
        pdb_file: 輸入 PDB 檔案路徑
        output_dir: 輸出目錄
        
    Returns:
        bool: 是否成功
    """
    pdb_path = Path(pdb_file)
    base_name = pdb_path.stem
    
    output_path = Path(output_dir)
    output_path.mkdir(parents=True, exist_ok=True)
    
    # 檢查是否已有結果
    pocket_result_dir = output_path / base_name
    if pocket_result_dir.exists():
        logger.debug(f"口袋檢測結果已存在，跳過: {pocket_result_dir}")
        return True
    
    # 運行 fpocket
    if not run_fpocket_docker(pdb_file, output_dir):
        return False
    
    # 解析口袋原子並儲存
    pocket_atoms = parse_pocket_atoms(pocket_result_dir)
    
    # 儲存口袋原子序號
    pocket_atoms_file = output_path / f"{base_name}_pocket_atoms.pkl"
    with open(pocket_atoms_file, 'wb') as f:
        pickle.dump(pocket_atoms, f)
    
    logger.info(f"已儲存口袋原子信息到: {pocket_atoms_file}")
    return True


def process_pdb_file(pdb_file: Union[str, Path], output_dir: Union[str, Path]) -> bool:
    """處理單個 PDB 檔案
    
    Args:
        pdb_file: 輸入 PDB 檔案路徑
        output_dir: 輸出目錄
        
    Returns:
        bool: 是否成功
    """
    try:
        return detect_pockets(pdb_file, output_dir)
    except Exception as e:
        logger.error(f"處理 {pdb_file} 時發生錯誤: {e}")
        return False


def process_directory(input_dir: Union[str, Path], output_dir: Union[str, Path]) -> int:
    """批次處理目錄中的所有 PDB 檔案
    
    Args:
        input_dir: 輸入目錄
        output_dir: 輸出目錄
        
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
        if process_pdb_file(structure_file, output_dir):
            success_count += 1
    
    logger.info(f"完成: 成功處理 {success_count}/{len(structure_files)} 個檔案")
    return success_count


if __name__ == '__main__':
    import argparse
    
    logging.basicConfig(level=logging.INFO, format='%(levelname)s: %(message)s')
    
    parser = argparse.ArgumentParser(description='Detect protein pockets using fpocket (Docker)')
    parser.add_argument('input', help='Input PDB file or directory')
    parser.add_argument('--output-dir', required=True, help='Output directory for pocket detection results')
    parser.add_argument('--dir', action='store_true', help='Process directory instead of single file')
    
    args = parser.parse_args()
    
    if args.dir:
        process_directory(args.input, args.output_dir)
    else:
        process_pdb_file(args.input, args.output_dir)
