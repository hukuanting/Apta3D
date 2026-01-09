from selenium import webdriver
from selenium.webdriver.common.by import By
from selenium.webdriver.support.ui import WebDriverWait
from selenium.webdriver.support import expected_conditions as EC
from selenium.webdriver.chrome.service import Service
from selenium.webdriver.chrome.options import Options
from selenium.webdriver.support.ui import Select
import pandas as pd
import time
import sys
import io
import re

# Force stdout to use UTF-8 encoding to prevent errors on Windows
if sys.stdout.encoding != 'utf-8':
    sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf-8')


def setup_driver():
    """
    設定 Chrome WebDriver
    """
    chrome_options = Options()
    chrome_options.add_argument('--headless')  # 無頭模式（背景執行）
    chrome_options.add_argument('--no-sandbox')
    chrome_options.add_argument('--disable-dev-shm-usage')
    chrome_options.add_argument('--disable-blink-features=AutomationControlled')
    chrome_options.add_argument('user-agent=Mozilla/5.0 (Windows NT 10.0; Win64; x64) AppleWebKit/537.36 (KHTML, like Gecko) Chrome/119.0.0.0 Safari/537.36')
    
    # 如果你想看到瀏覽器操作過程，註解掉上面的 '--headless' 行
    
    driver = webdriver.Chrome(options=chrome_options)
    return driver

def apply_filters(driver):
    """
    套用篩選條件：DNA 和 Protein
    """
    try:
        # 等待頁面載入
        wait = WebDriverWait(driver, 10)
        
        # 選擇 Target Type: Protein
        category_select = Select(wait.until(
            EC.presence_of_element_located((By.ID, "category-filter"))
        ))
        category_select.select_by_value("Protein")
        print("[V] 已選擇 Target Type: Protein")
        time.sleep(2)
        
        # 檢查篩選後的結果數量
        try:
            # 嘗試找到顯示結果數量的元素
            result_info = driver.find_elements(By.XPATH, "//*[contains(text(), 'Showing') or contains(text(), 'Results') or contains(text(), 'entries')]")
            if result_info:
                print(f"  篩選後資訊: {result_info[0].text}")
        except:
            pass
        
        # 選擇 Chemistry Type: DNA
        chemistry_select = wait.until(
            EC.presence_of_element_located((By.ID, "chemistry-filter"))
        )
        # 使用 JavaScript 選擇 DNA 選項（更可靠）
        driver.execute_script("""
            var select = arguments[0];
            for(var i=0; i < select.options.length; i++){
                if(select.options[i].value == 'DNA'){
                    select.options[i].selected = true;
                }
            }
            // 觸發 change 事件
            var event = new Event('change', { bubbles: true });
            select.dispatchEvent(event);
        """, chemistry_select)
        
        print("[V] 已選擇 Chemistry Type: DNA")
        time.sleep(3)
        
        # 再次檢查結果數量
        try:
            result_info = driver.find_elements(By.XPATH, "//*[contains(text(), 'Showing') or contains(text(), 'Results') or contains(text(), 'entries')]")
            if result_info:
                print(f"  最終篩選資訊: {result_info[0].text}")
        except:
            pass
        
        # 嘗試找到並點擊任何可能的「顯示全部」或類似按鈕
        try:
            show_all_buttons = driver.find_elements(By.XPATH, "//button[contains(text(), 'Show') or contains(text(), 'All') or contains(text(), 'Load')]")
            if show_all_buttons:
                print(f"  找到 {len(show_all_buttons)} 個可能的載入按鈕")
                for btn in show_all_buttons:
                    if btn.is_displayed():
                        print(f"  嘗試點擊: {btn.text}")
                        btn.click()
                        time.sleep(2)
        except:
            pass
        
        return True
    except Exception as e:
        print(f"套用篩選時發生錯誤: {str(e)}")
        return False

def get_aptamer_links(driver):
    """
    獲取所有符合條件的 aptamer 連結
    """
    try:
        # 等待表格或列表載入
        time.sleep(3)
        
        # 嘗試滾動頁面載入所有內容
        print("正在滾動頁面載入所有內容...")
        last_height = driver.execute_script("return document.body.scrollHeight")
        scroll_attempts = 0
        max_attempts = 20
        
        while scroll_attempts < max_attempts:
            # 滾動到底部
            driver.execute_script("window.scrollTo(0, document.body.scrollHeight);")
            time.sleep(2)
            
            # 計算新的滾動高度並與上次比較
            new_height = driver.execute_script("return document.body.scrollHeight")
            
            # 檢查目前有多少連結
            current_links = driver.find_elements(By.XPATH, "//a[contains(@href, '/aptamers/')] ")
            print(f"  滾動 {scroll_attempts + 1} 次，目前找到 {len(current_links)} 個連結")
            
            if new_height == last_height:
                # 如果高度沒變，再等一下確認
                time.sleep(2)
                new_height = driver.execute_script("return document.body.scrollHeight")
                if new_height == last_height:
                    print("  已到達頁面底部")
                    break
            
            last_height = new_height
            scroll_attempts += 1
        
        # 再滾回頂部，確保所有元素都已載入
        driver.execute_script("window.scrollTo(0, 0);")
        time.sleep(1)
        
        # 找到所有 aptamer 連結
        links = driver.find_elements(By.XPATH, "//a[contains(@href, '/aptamers/')] ")
        print(f"\n共找到 {len(links)} 個可能的連結")
        
        aptamer_data = []
        for link in links:
            href = link.get_attribute('href')
            title = link.get_attribute('title') or link.text.strip()
            
            # 過濾掉不是具體 aptamer 的連結
            if href and '/aptamers/' in href and href.endswith('/') and href != 'https://www.aptagen.com/aptamers/':
                aptamer_data.append({
                    'url': href,
                    'title': title
                })
        
        # 去重
        unique_aptamers = {item['url']: item['title'] for item in aptamer_data}
        
        print(f"過濾後剩餘 {len(unique_aptamers)} 個有效的 aptamer 連結")
        
        return unique_aptamers
    
    except Exception as e:
        print(f"獲取連結時發生錯誤: {str(e)}")
        return {}

def get_aptamer_details(driver, url):
    """
    獲取單個 aptamer 的詳細資訊
    """
    try:
        driver.get(url)
        wait = WebDriverWait(driver, 10)
        
        # 等待頁面載入
        time.sleep(1)
        
        # 獲取 Target
        target = None
        try:
            # 尋找包含 "Target:" 的 label
            target_elements = driver.find_elements(By.XPATH, "//div[@class='info-item']//label[contains(text(), 'Target:')] ")
            if target_elements:
                # 找到對應的 span
                parent = target_elements[0].find_element(By.XPATH, "..")
                target_span = parent.find_element(By.TAG_NAME, "span")
                target = target_span.text.strip()
        except Exception as e:
            print(f"  無法獲取 Target: {str(e)}")
        
        # 獲取 Sequence
        sequence = ""
        try:
            # 找到所有序列相關的元素
            sequence_elements = driver.find_elements(By.XPATH, "//*[contains(@class, 'sequence-block')] | //*[contains(@class, 'sequence-base')]")
            
            if not sequence_elements:
                # 如果找不到，嘗試一個更大的容器
                sequence_container = driver.find_element(By.XPATH, "//*[contains(@class, 'sequence-container')] | //div[h3[contains(text(), 'Sequence')]]/div[2]")
                full_text = sequence_container.text
            else:
                # 獲取包含所有序列塊的父級元素的文本
                parent_element = sequence_elements[0].find_element(By.XPATH, "./..")
                full_text = parent_element.text

            # 清理序列
            # 移除所有非 ATCG 的字符，並轉換為大寫
            sequence = re.sub(r'[^ATCG]', '', full_text, flags=re.IGNORECASE).upper()

        except Exception as e:
            print(f"  無法獲取 Sequence: {str(e)}")
        
        return {
            'Target': target,
            'Sequence': sequence,
            'URL': url
        }
    
    except Exception as e:
        print(f"  獲取詳細資訊時發生錯誤: {str(e)}")
        return None

def main():
    """
    主函數
    """
    print("=" * 60)
    print("Aptagen DNA Aptamer 爬蟲 (Selenium 版本)")
    print("篩選條件: Chemistry Type = DNA, Target Type = Protein")
    print("=" * 60)
    print()
    
    driver = None
    
    try:
        # 設定瀏覽器
        print("正在啟動 Chrome 瀏覽器...")
        driver = setup_driver()
        
        # 前往主頁面
        base_url = "https://www.aptagen.com/apta-index/"
        print(f"正在載入頁面: {base_url}")
        driver.get(base_url)
        time.sleep(3)  # 等待頁面完全載入
        
        # 套用篩選條件
        print("\n正在套用篩選條件...")
        if not apply_filters(driver):
            print("無法套用篩選條件，程式終止")
            return
        
        # 等待篩選結果更新
        print("等待篩選結果更新...")
        time.sleep(5)
        
        # 儲存截圖以便除錯
        try:
            driver.save_screenshot("after_filter.png")
            print("已儲存截圖: after_filter.png")
        except:
            pass
        
        # 獲取所有 aptamer 連結
        print("\n正在收集 aptamer 連結...")
        aptamer_links = get_aptamer_links(driver)
        
        if not aptamer_links:
            print("未找到任何 aptamer 連結")
            return
        
        print(f"找到 {len(aptamer_links)} 個 aptamer")
        
        # 抓取每個 aptamer 的詳細資訊
        print("\n開始抓取詳細資訊...")
        results = []
        
        for i, (url, title) in enumerate(aptamer_links.items(), 1):
            print(f"\n[{i}/{len(aptamer_links)}] {title}")
            
            details = get_aptamer_details(driver, url)
            
            if details and details['Target'] and details['Sequence']:
                results.append({
                    'Title': title,
                    'Target': details['Target'],
                    'Sequence': details['Sequence'],
                    'URL': details['URL']
                })
                print(f"  [V] Target: {details['Target']}")
                print(f"  [V] Sequence length: {len(details['Sequence'])} bp")
            else:
                print(f"  [X] 無法獲取完整資訊")
            
            # 避免請求過快
            time.sleep(1)
        
        if not results:
            print("\n未找到符合條件的資料")
            return
        
        # 轉換為 DataFrame
        df = pd.DataFrame(results)
        
        print("\n" + "=" * 60)
        print(f"總共找到 {len(df)} 筆資料")
        print("=" * 60)
        
        # 顯示前幾筆資料
        print("\n前 5 筆資料預覽:")
        print(df[['Title', 'Target']].head().to_string())
        
        # 儲存為 CSV
        output_file = r"C:\Users\USER\Desktop\mLab\code\project\data\aptagen_dna_protein_aptamers_fixed.csv"
        df.to_csv(output_file, index=False)
        
        print(f"\n[V] 資料已儲存至: {output_file}")
        print(f"[V] 共 {len(df)} 筆資料")
        
        # 顯示統計資訊
        print("\n統計資訊:")
        print(f"- 平均序列長度: {df['Sequence'].str.len().mean():.0f} bp")
        print(f"- 最短序列: {df['Sequence'].str.len().min()} bp")
        print(f"- 最長序列: {df['Sequence'].str.len().max()} bp")
        print(f"- 不同 Target 數量: {df['Target'].nunique()}")
    
    except Exception as e:
        print(f"\n錯誤: {str(e)}")
        import traceback
        traceback.print_exc()
    
    finally:
        # 關閉瀏覽器
        if driver:
            print("\n正在關閉瀏覽器...")
            driver.quit()
            print("完成！")

if __name__ == "__main__":
    main()
