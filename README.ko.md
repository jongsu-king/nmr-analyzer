# NMR Analyzer — 1D·2D NMR 스펙트럼 분석 프로그램

[English](README.md) · **한국어**

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.23682459.svg)](https://doi.org/10.5281/zenodo.23682459)
[![최신 릴리스](https://img.shields.io/github/v/release/jongsu-king/nmr-analyzer)](https://github.com/jongsu-king/nmr-analyzer/releases/latest)
[![Build applications](https://github.com/jongsu-king/nmr-analyzer/actions/workflows/build.yml/badge.svg)](https://github.com/jongsu-king/nmr-analyzer/actions/workflows/build.yml)
[![라이선스: MIT](https://img.shields.io/badge/license-MIT-blue.svg)](LICENSE)

**1D와 2D NMR 스펙트럼**을 보고 분석하는 데스크톱 프로그램입니다. Bruker 실험 폴더와 이를 압축한 zip, ACD/Labs `.esp`, JCAMP-DX 파일을 읽고 원시 FID도 처리합니다. 피크 찾기, 다중선(multiplet) 분석, 선모양 피팅, 적분과 전환율·몰비 계산, 2D 등고선 표시와 교차 피크 찾기, SMILES 구조와 적분값의 대조를 할 수 있습니다.

순수 Python과 tkinter로 만들었고 **외부 패키지를 쓰지 않습니다**. 프로그램 화면은 영어입니다.

![겹쳐 그린 1H 스펙트럼 두 개와 피크, 음영으로 표시한 적분 구간, 적분 표가 있는 메인 창](docs/01-main.png)

방향족 영역에서 스펙트럼 두 개를 겹쳐 놓은 화면입니다. 기준선을 보정하고, 피크를 찾고, 적분값을 지정하고, 다중선 하나를 개별 선으로 분리한 상태입니다. 적분 표에는 구간별 다중도와 *J* 값이 나옵니다. 그래프를 가로지르는 옅은 선이 0이라서 위상이나 기준선 오차가 바로 눈에 띕니다.

## 목차

- [설치](#설치)
- [빠른 시작: 교육용 데이터](#빠른-시작-교육용-데이터)
- [지원 형식](#지원-형식)
- [작업 순서](#작업-순서)
- [명령줄과 Python](#명령줄과-python)
- [작동 방식](#작동-방식)
- [구현 노트](#구현-노트)
- [테스트와 검증](#테스트와-검증)
- [한계](#한계)
- [문제 해결](#문제-해결)
- [교육 자료](#교육-자료)
- [직접 빌드하기](#직접-빌드하기)
- [인용](#인용)
- [기여와 문제 신고](#기여와-문제-신고)

## 설치

[최신 릴리스](https://github.com/jongsu-king/nmr-analyzer/releases/latest)에서 자기 컴퓨터에 맞는 파일을 고르세요. Python을 설치할 필요는 없습니다.

![Windows, macOS, Linux, Python용 파일 표가 있는 1.6.1 릴리스 페이지](docs/release-page.png)

*1.6.1 릴리스 페이지입니다. 같은 파일이 페이지 아래쪽 **Assets**에도 있습니다.*

| 사용 환경 | 파일 (1.6.1) | 크기 | 방법 |
|---|---|---:|---|
| **Windows 10/11** | [`NMR-Analyzer-1.6.1-windows-x64-setup.exe`](https://github.com/jongsu-king/nmr-analyzer/releases/download/v1.6.1/NMR-Analyzer-1.6.1-windows-x64-setup.exe) | 10.5 MB | 실행하면 현재 사용자용으로 설치됩니다(관리자 권한 불필요). 시작 메뉴 항목과 `.esp`, `.jdx`, `.nmrs`의 *연결 프로그램*이 등록됩니다. |
| **Windows** (설치 없이) | [`NMR-Analyzer-1.6.1-windows-x64-portable.zip`](https://github.com/jongsu-king/nmr-analyzer/releases/download/v1.6.1/NMR-Analyzer-1.6.1-windows-x64-portable.zip) | 12.3 MB | 아무 곳에나 풀고 `NMR-Analyzer.exe`를 실행합니다. 레지스트리에는 아무것도 쓰지 않습니다. |
| **macOS 11 이상, Apple 실리콘** (M1–M4) | [`NMR-Analyzer-1.6.1-macos-arm64.dmg`](https://github.com/jongsu-king/nmr-analyzer/releases/download/v1.6.1/NMR-Analyzer-1.6.1-macos-arm64.dmg) | 13.1 MB | 열어서 앱을 응용 프로그램 폴더로 끌어 놓습니다. |
| **macOS 11 이상, Intel** | [`NMR-Analyzer-1.6.1-macos-x86_64.dmg`](https://github.com/jongsu-king/nmr-analyzer/releases/download/v1.6.1/NMR-Analyzer-1.6.1-macos-x86_64.dmg) | 13.9 MB | 열어서 앱을 응용 프로그램 폴더로 끌어 놓습니다. |
| **Ubuntu 22.04 이상 / Debian 12 이상** | [`nmr-analyzer_1.6.1_amd64.deb`](https://github.com/jongsu-king/nmr-analyzer/releases/download/v1.6.1/nmr-analyzer_1.6.1_amd64.deb) | 19.7 MB | `sudo apt install ./nmr-analyzer_1.6.1_amd64.deb` |
| **그 밖의 Linux** (x86-64, glibc 2.35 이상) | [`NMR-Analyzer-1.6.1-linux-x86_64.tar.gz`](https://github.com/jongsu-king/nmr-analyzer/releases/download/v1.6.1/NMR-Analyzer-1.6.1-linux-x86_64.tar.gz) | 25.1 MB | 풀고 `NMR-Analyzer/install.sh`를 실행하거나(현재 사용자용), `NMR-Analyzer/NMR-Analyzer`를 바로 실행합니다. |
| **Python 3.8 이상** | [`nmranalyzer-1.6.1-py3-none-any.whl`](https://github.com/jongsu-king/nmr-analyzer/releases/download/v1.6.1/nmranalyzer-1.6.1-py3-none-any.whl) | 115 KB | `pip install`로 설치합니다(tkinter 필요). |

같은 페이지의 `SHA256SUMS.txt`에 모든 파일의 체크섬이 있습니다. Mac 종류 확인, 첫 실행 경고, 제거, 무인 설치까지 다룬 전체 안내는 [docs/INSTALL.md](docs/INSTALL.md)(영어)에 있습니다.

### 자동 업데이트

설치한 프로그램은 스스로 최신 상태를 유지합니다. 하루에 한 번 GitHub에 새 릴리스가 있는지 묻고, 있으면 시스템에 맞는 파일을 받아 `SHA256SUMS.txt`와 대조한 뒤 프로그램을 닫을 때 설치합니다. *Restart now*를 고르면 바로 설치합니다. **Help → Automatic updates**에서 *download and install*(받아서 설치), *only tell me*(알리기만), *off*(끄기)를 고르고, **Help → Check for updates…** 메뉴로 바로 확인할 수 있습니다. 전송되는 정보는 프로그램 이름과 버전뿐입니다. 소스로 실행하거나 pip로 설치한 프로그램은 건드리지 않고 업데이트 명령만 보여 줍니다. 자세한 내용은 [docs/INSTALL.md](docs/INSTALL.md#automatic-updates)에 있습니다.

**Mac이나 Linux에 1.6.0을 설치했다면 1.6.1을 한 번 직접 설치하세요.** 1.6.0은 이 시스템에서 GitHub 인증서를 확인하지 못해 업데이트를 찾지 못합니다. Windows의 1.6.0은 정상적으로 업데이트됩니다.

### Windows

코드 서명이 없는 빌드라 Windows가 알 수 없는 게시자라고 경고합니다. 인증서는 해마다 수백 달러가 드는데 이 프로그램은 연구실용 도구입니다. *"Windows의 PC 보호"* 파란 화면이 나오면 **추가 정보**를 누르고 **실행**을 누르세요.

### macOS

같은 이유로 macOS도 서명되지 않은 앱의 첫 실행을 막습니다. **시스템 설정 → 개인정보 보호 및 보안**을 열고 아래로 내려 NMR Analyzer 안내 옆의 **그래도 열기**를 누른 뒤 확인하세요. macOS 14 이하에서는 앱을 오른쪽 클릭하고 **열기**를 골라도 됩니다. 한 번만 하면 됩니다.

대신 *"NMR Analyzer"이(가) 손상되었다*는 안내가 나오면 macOS가 받은 파일을 격리한 것입니다. 다음 명령으로 표시를 지우세요.

```bash
xattr -dr com.apple.quarantine /Applications/NMR-Analyzer.app
```

### 소스에서 실행

tkinter가 있는 Python 3.8 이상이 있으면 빌드 없이 바로 실행할 수 있습니다.

```bash
git clone https://github.com/jongsu-king/nmr-analyzer.git
cd nmr-analyzer
python3 -m nmranalyzer                          # 빈 창으로 시작, File > Open 사용
python3 -m nmranalyzer spectrum.esp data.zip    # 파일을 바로 열기
```

macOS Finder에서는 **`run.command`**, Windows에서는 **`run.bat`** 파일을 두 번 클릭하고, Linux에서는 `./run.sh`를 실행해도 됩니다.

`nmr-analyzer` 명령을 PATH에 넣거나 릴리스의 wheel을 설치하려면 다음과 같이 합니다.

```bash
pip install .                                   # 복제한 저장소에서
pip install nmranalyzer-1.6.1-py3-none-any.whl  # 릴리스 파일로
nmr-analyzer
```

tkinter는 python.org 배포판에 들어 있습니다. Homebrew의 Python에서는 `brew install python-tk`, Debian/Ubuntu에서는 `sudo apt install python3-tk`가 필요합니다.

## 빠른 시작: 교육용 데이터

저장소의 [`education/datasets/`](education/datasets)에 정답을 아는 작은 시뮬레이션 스펙트럼 다섯 개가 있습니다. 자기 데이터를 열기 전에 프로그램을 익히기 좋습니다.

1. **File → Open Data Files…** 메뉴로 `education/datasets/01-ethyl-acetate.jdx`를 엽니다.
2. 도구막대의 **Integrate**를 누릅니다. 피크를 찾아 구간 세 개를 만듭니다. 4.12 ppm의 사중선, 2.04 ppm의 단일선, 1.26 ppm의 삼중선이며, 사중선과 삼중선의 *J*는 7.1 Hz입니다.
3. **Integrals** 탭의 첫 행을 고르고 *Set H =* 아래에 `2`를 넣은 뒤 **Assign**을 누릅니다. *Relative* 열이 2.00, 2.88, 2.97로 바뀝니다. 실제 조성은 2 : 3 : 3입니다.
4. **Report** 탭에서 문장 형태의 결과를 보거나, **File → Export → Plot as SVG…** 메뉴로 그래프를 저장합니다.

![피크 표시와 음영 구간 세 개가 있는 에틸 아세테이트 시뮬레이션 스펙트럼의 SVG 내보내기 결과](docs/04-svg-export.png)

*프로그램의 내보내기 함수로 `01-ethyl-acetate.jdx`(교육용 시뮬레이션 데이터)를 저장한 SVG입니다. 여기서는 구간 경계를 0.12–0.14 ppm 폭으로 직접 정했습니다. 넓은 구간에는 선의 꼬리가 더 들어가므로 두 CH₃ 값이 2.97과 2.98로 나옵니다.*

## 지원 형식

| 입력 | 읽는 내용 |
|---|---|
| Bruker 폴더 또는 `.zip` | `acqus`가 있는 모든 실험. 원시 `fid`, 처리된 `1r` + `1i`. 2D는 처리된 `2rr` **또는** 원시 `ser` |
| ACD/Labs `.esp` | 실수부와 허수부 스펙트럼, 기준이 맞춰진 ppm 축, 측정 메타데이터 |
| JCAMP-DX `.jdx` / `.dx` | PAC, SQZ, DIF, DUP 형식의 `XYDATA`와 NTUPLES `DATA TABLE`, 여러 블록이 있는 LINK 파일, FID |

실험 번호가 여러 개 든 zip은 한 번에 모두 불러옵니다. 데이터를 `pdata/2` 이후로 다시 처리해서 `pdata/1`이 없으면 실제로 데이터가 있는 가장 작은 처리 번호를 쓰고, 어느 번호를 썼는지 Info 탭에 남깁니다.

| 출력 | 내용 |
|---|---|
| 세션 `.nmrs` | 보정, 처리 설정, 적분 구간, 지정한 양성자 수가 든 JSON. 스펙트럼 자체는 들어 있지 않음 |
| 그래프 `.svg` 또는 `.ps` | 그래프. SVG에는 피크 이름과 적분값이 실제 텍스트로 들어감 |
| 피크 목록 `.csv` | `ppm, Hz, height` |
| 적분 `.csv` | `from_ppm, to_ppm, centre_ppm, integral, relative, protons, multiplet, J_Hz` |
| 보고서 `.txt` | 실험 항목용 문장, 상대 적분값, 조성 |
| 구조 그림 `.svg` | 구조 창에서 저장 |

## 작업 순서

1. **데이터 열기.** 스펙트럼마다 색과 목록의 한 줄이 주어집니다. *On* 열을 누르면 그래프에 보이거나 숨겨집니다.
2. **처리** (왼쪽 패널). 선폭 넓힘(line broadening)과 제로 필링에는 원시 FID가 필요합니다. 위상 보정과 기준선 보정은 모든 스펙트럼에 쓸 수 있습니다. *Auto Phase*는 음의 스펙트럼 면적이 최소가 되도록 PH0/PH1을 맞춥니다. *Apply to all spectra*는 설정을 목록 전체에 적용하므로, 스펙트럼을 겹쳐 비교하기 전에 쓰면 좋습니다.
3. **화면 이동.**

   | | |
   |---|---|
   | 끌기 | 고른 구간으로 확대. 상자를 *세로로 길게* 그리면 세기도 함께 맞춤 |
   | 오른쪽 버튼으로 끌기 | 이동 |
   | 휠 | 포인터 위치에서 스크롤한 만큼 확대·축소 |
   | shift+휠 | 세기 |
   | ctrl/cmd+휠 | 이동 |
   | 두 번 클릭 | 스펙트럼 전체 |
   | ← → | 이동 · ↑ ↓ 세기 · `+` `-` 확대·축소 · `Home` 초기화 |
   | `<` `>` 버튼, ⌘\[ ⌘\] , Backspace | 이전 보기와 다음 보기 |

   휠 확대는 눈금 수가 아니라 스크롤한 양에 비례하므로 트랙패드에서도 튀지 않고 부드럽게 움직입니다. 보기는 데이터 범위 안으로 제한되어 축소하다가 스펙트럼을 놓치지 않습니다. 확대와 이동은 모두 기억되어 `<`로 되짚어 갈 수 있습니다.

   십자선이 포인터를 따라다니고, 상태 줄에 ppm과 Hz 단위의 위치, 커서 아래의 세기, 가장 가까운 피크가 나옵니다. 끄는 동안에는 구간의 폭이 ppm과 Hz로 표시됩니다.

   여러 스펙트럼을 불러왔을 때 View 메뉴에서 스펙트럼을 쌓아 그리거나, 각각의 높이로 정규화하거나, 6–9 ppm 또는 0–5 ppm으로 바로 이동할 수 있습니다.
4. **피크 찾기.** *화면에 보이는* 구간에서만 찾으므로 먼저 관심 있는 범위로 확대하세요. *Sensitivity*를 올리면 잡음을 더 많이 걸러 냅니다.
5. **적분.** Integrate 모드에서 신호 위를 끌거나, *Auto Integrate*를 눌러 찾은 피크를 구간으로 자동으로 묶습니다.
6. **양성자 수 지정.** 구간을 고르고 양성자 수를 넣은 뒤 *Assign*을 누릅니다. 나머지 적분값은 이 값에 맞춰 환산되고, 정수로 반올림하지 않은 채 `2.88H`처럼 측정값 그대로 나옵니다. 구간을 하나도 지정하지 않으면 보고서에는 상대 적분값만 나오며 `nH` 값을 지어내지 않습니다.
7. **보고서와 내보내기.** Report 탭이 실험 항목용 문장과 조성을 만들어 줍니다. File > Export에서 피크와 적분 CSV, SVG 또는 PostScript 그래프를 저장합니다.

### 축 보정

*Calibrate to solvent peak*를 누르면 잔류 용매선이 문헌값으로 옮겨집니다(Fulmer *et al.*, *Organometallics* **2010**, *29*, 2176). 용매는 파일의 메타데이터에서 읽고, 짧은 표기와 긴 표기를 모두 알아봅니다(`TFA-d`, `TRIFLUOROACETIC ACID-d`).

그 밖의 경우에는 Reference 모드에서 피크를 클릭하고(가장 가까운 극대점에 붙습니다), 실제 화학적 이동을 넣은 뒤 Apply를 누릅니다. 어느 쪽이든 축이 움직이면 기존 피크와 적분 구간도 함께 움직이므로 적분값은 원래 신호에 그대로 붙어 있습니다.

### 선모양 피팅

구간을 고르고 *Fit lines*를 누릅니다. 겹친 신호를 유사 포크트(pseudo-Voigt) 선의 합으로 피팅하고, Fit 탭에 분리된 선마다 화학적 이동, 반치폭(FWHM), 면적을 보여 줍니다. 피팅한 전체 곡선과 각 성분은 스펙트럼 위에 그려집니다.

두 다중선이 겹치면 단순 적분은 경계를 어디에 두느냐에 따라 달라지므로 이 기능을 쓰세요. 피팅한 면적은 **국소 기준선을 뺀 값**이라 단순 적분보다 작습니다. 적분 열과 비교하지 말고 피팅한 면적끼리 비교하세요. Fit 탭에는 잔차가 가장 높은 선에 대한 백분율로 나옵니다. 약 10 %를 크게 넘으면 모델이 데이터를 잘 설명하지 못한 것입니다.

![왼쪽: 위상이 틀어진 삼중선의 자동 위상 보정 전후. 오른쪽: 겹친 두 선을 선 피팅으로 분리한 결과](docs/05-phase-and-fit.png)

*교육용 파일 두 개를 프로그램의 위상 보정과 피팅 함수로 처리하고 matplotlib으로 그렸습니다. 왼쪽: 자동 위상 보정으로 에탄올의 적분비가 2.13 : 1.03 : 3에서 1.97 : 0.98 : 3으로 바뀝니다(참값 2 : 1 : 3). 오른쪽: 폭이 6 Hz인 두 선이 8 Hz밖에 떨어져 있지 않아도 면적비 2 : 1이 그대로 나옵니다.*

### 전환율과 몰비

둘 이상의 구간에 양성자 수를 지정하면 Report 탭에 조성 항목이 추가됩니다. 양성자 하나당 적분값, 성분별 mol %, 그리고 **지정한 구간 가운데 화학적 이동이 가장 큰 것**을 출발 물질로 보고 계산한 전환율이 나옵니다. 셋 이상이면 생성물 비율도 표시합니다.

이 규칙이 자기 반응에 맞는지 확인하세요. `03-conversion.jdx`에서는 2.10 ppm 신호가 출발 물질이고 2.35 ppm 신호가 생성물입니다. 따라서 표시되는 40.3 %는 남아 있는 출발 물질의 비율이고, 전환율은 100 − 40.3 = 59.7 %입니다(참값 60 %).

### 2D 스펙트럼

`acqu2s`가 든 Bruker 폴더나 zip을 열면 2D 창이 따로 열립니다. 나머지는 `Tools > 2D Spectra`에 나열됩니다.

![COSY 등고선, 대각선 안내선, 스카이라인 투영, 교차 피크 목록이 있는 2D 창](docs/02-2d.png)

원시 `ser`를 변환한 COSY입니다. 대각선 안내선, 스카이라인 투영, 찾은 교차 피크가 함께 보입니다.

처리된 `2rr`이 있으면 그대로 씁니다. 측정만 하고 TopSpin에서 처리하지 않았다면 원시 `ser`를 변환합니다. F2를 행마다 변환한 뒤, `##$FnMODE`의 검출 방식(States, States-TPPI, TPPI, Echo-Antiecho, QF)에 맞춰 간접 차원을 조립하고 변환합니다. 어떤 방식을 썼는지, 데이터가 `2rr`과 원시 FID 중 어디에서 왔는지는 Info 패널에 남습니다.

등고선은 화면에 보이는 영역을 화면 해상도로 다시 계산하므로, 확대하면 거친 격자가 커지는 대신 세부가 드러납니다. *Base level %* 값은 가장 낮은 등고선을 최대점에 대한 비율로 정하고, *Lower* / *Raise*는 이를 일정한 비율로 내리거나 올립니다. 약한 상관 신호를 잡음에서 찾아낼 때 쓰는 방법입니다. 음의 등고선은 빨간색이라, 위상 감응 HSQC/HMBC에서 양의 신호와 구별됩니다.

위쪽(F2)과 왼쪽(F1)에 스카이라인 투영이 있고, 동핵 실험에는 대각선 안내선이 나옵니다. *Pick Peaks*는 교차 피크를 나열하며, 동핵 스펙트럼에서는 대각선을 자동으로 뺍니다.

### 구조 확인

`Tools > Structure`에 SMILES 문자열을 넣으면 구조를 그리고 분자식, 분자량, 불포화도(DBE), 고리 수를 보여 줍니다. 결합 관계에서 예측한 ¹H와 ¹³C 환경, 각각의 추정 화학적 이동도 나옵니다.

![3-아이오도카바졸 구조, 예측한 양성자 환경, 측정한 적분값이 있는 구조 창](docs/03-structure.png)

그림에서 **원자를 클릭**해 양성자 환경을 고르고, 메인 창에서 적분 구간을 고른 뒤 **Link**를 누릅니다. 그러면 적분 표와 보고서의 그 구간에 환경 이름이 붙고, 양성자 수가 구조에서 채워지고, 원자가 강조됩니다. 연결은 실행 취소에도 유지되며 세션에 저장됩니다.

*Check against spectrum*을 누르면 활성 스펙트럼의 적분값 합이 그 분자식의 양성자 수와 같아지도록 배율을 맞춥니다. 그런 다음 구간마다 크기와 예측한 화학적 이동 **둘 다** 맞는 환경을 찾습니다.

일부러 그렇게 만든 주의점이 세 가지 있습니다.

* 적분 크기만으로는 **판정하지 않습니다**. 배율이 자유로우면 거의 모든 구조가 정수에 가깝게 맞을 수 있습니다. 초기 버전은 실제 에탄올 스펙트럼에서 톨루엔에 에탄올보다 높은 점수를 주었습니다. 화학적 이동까지 맞아야 한다고 요구해야 틀린 구조가 걸러집니다. 7.9 ppm에 있는 메틸 크기의 적분값은 면적이 아무리 깔끔하게 나뉘어도 지방족 CH₃일 수 없습니다.
* 화학적 이동은 가산성 규칙으로 구한 추정값입니다. ¹H는 대략 ±0.35 ppm, ¹³C는 ±5–12 ppm이고, 변형이 크거나 전하를 띠거나 공액이 특이한 분자에서는 더 나쁩니다. 그래서 값 하나가 아니라 범위로 표시합니다. 치환기가 여럿인 탄소가 약점입니다. 클로로폼은 실제 7.26인데 8.1로 나옵니다. 염소 세 개의 α 효과가 단순히 더해지지 않기 때문입니다.
* 부분입체이성질성(diastereotopic) 양성자는 **나눕니다**. 분자에 입체중심이 있거나, 탄소가 고리에 있거나, 전구 카이랄(prochiral) 중심 옆에 있으면 CH₂를 두 신호로 셉니다. 입체중심 때문에 같은 가지 둘이 서로 달라지는 경우도 나누므로, 발린의 아이소프로필은 6H 신호 하나가 아니라 3H 신호 둘이 됩니다. 입체중심은 SMILES에 `@`/`@@`가 있으면 그것을 쓰고, 없으면 결합 관계에서 찾습니다. 회전 장벽은 여전히 무시하므로 DMF의 N-메틸 두 개는 하나로 셉니다.

통과하는 예를 보려면 `05-unknown.jdx`를 열고 **Integrate**를 누른 뒤 `CC(=O)c1ccc(C)cc1`(4-메틸아세토페논)과 대조해 보세요. 신호 네 개가 모두 맞습니다. 맞는 구조가 떨어지는 경우도 있습니다. 에틸 아세테이트는 2.04 ppm의 아세테이트 CH₃가 추정값 2.94(2.5–3.3) ppm보다 너무 낮아서 통과하지 못합니다. nmrshiftdb2의 신호가 지정된 스펙트럼 581개로 시험했을 때, 모두 맞아야 통과시키는 이 판정은 맞는 구조의 2.8 %만(틀린 구조는 0.4 %) 통과시켰습니다. 그래서 통과하지 못했다는 결과만으로는 알 수 있는 것이 거의 없습니다. [테스트와 검증](#테스트와-검증)을 참고하세요.

이것은 일관성 검사이지 증명이 아닙니다. 겹친 신호나 적분을 빠뜨린 구간은 틀린 구조와 똑같아 보이며, 창에도 그렇게 적혀 있습니다.

### 세션

*File > Save*는 보정, 처리 설정, 적분 구간, 지정한 양성자 수를 `.nmrs` JSON 파일에 저장합니다. 스펙트럼 자체는 저장하지 않고 열 때 원래 경로에서 다시 읽습니다. 원본 데이터를 옮겼다면 찾지 못한 파일을 알려 줍니다.

### 문서와 실행 취소

프로그램은 세션 문서를 기준으로 동작합니다. `File > Save`는 현재 `.nmrs` 파일에 쓰고 이름은 처음 한 번만 묻습니다. 저장하지 않은 변경이 있으면 제목 표시줄에 `*`가 붙고, New, Open, Quit은 먼저 저장할지 묻습니다. `File > Open Recent`는 최근 파일 열 개를 기억합니다.

분석 동작(피크 찾기, 적분, 지정, 보정)은 40단계까지 실행 취소할 수 있고, Edit 메뉴에 무엇이 취소되는지 이름이 나옵니다.

### 키보드

mod는 macOS에서 ⌘, 다른 시스템에서 Ctrl입니다. 전체 목록은 **Help → Keyboard Shortcuts**에 있습니다.

| 키 | 동작 |
|---|---|
| mod+O, mod+Shift+O | 데이터 열기, 세션 열기 |
| mod+S, mod+Shift+S | 저장, 다른 이름으로 저장 |
| mod+Z, mod+Shift+Z | 실행 취소, 다시 실행 |
| mod+P | 자동 위상 보정 |
| mod+K, mod+I, mod+F | 피크 찾기, 자동 적분, 선 피팅 |
| mod+L | 용매 피크로 축 보정 |
| mod+D | 구조 창 |
| mod+C | 보고서 복사 |
| `1` `2` `3` `4` | 마우스 모드: 확대, 적분, 피크, 기준 |

## 명령줄과 Python

```text
nmr-analyzer [FILE ...]     Bruker 폴더나 zip, .esp, .jdx/.dx, .nmrs 열기
  -h, --help                사용법 표시
  -V, --version             버전 표시
  --selftest [--out FILE]   창 없이 합성 스펙트럼 처리
  --update                  새 릴리스를 찾아 설치
```

자체 검사는 짧은 JSON 결과를 출력합니다. 릴리스 빌드도 이것으로 확인합니다.

```console
$ python3 -m nmranalyzer --selftest
{
  "version": "1.6.1",
  "frozen": false,
  "strongest_line_hz": -399.9,
  "ok": true
}
```

파일 읽기와 분석 코드는 창이나 tkinter 없이도 돌아가므로 스크립트에서도 쓸 수 있습니다. 복제한 저장소에서 실행합니다.

```python
from nmranalyzer import analysis, nmrio

spec = nmrio.load("education/datasets/01-ethyl-acetate.jdx")[0]
for lo, hi, protons in ((4.05, 4.19, 2), (1.98, 2.10, None), (1.19, 1.33, None)):
    region = analysis.Region(lo, hi)
    region.protons = protons              # 사중선에만 양성자 수를 지정
    analysis.integrate_region(spec, region)
    spec.regions.append(region)

for region, h in zip(spec.regions, analysis.normalise(spec.regions)):
    m = region.multiplet
    print("%.2f ppm  %-2s J = %s Hz  %.2f H" % (
        m.center_ppm, m.pattern, ["%.1f" % j for j in m.couplings], h))
```

```text
4.12 ppm  q  J = ['7.1'] Hz  2.00 H
2.04 ppm  s  J = [] Hz  2.97 H
1.26 ppm  t  J = ['7.1'] Hz  2.98 H
```

## 작동 방식

```mermaid
flowchart LR
    A["Bruker 폴더 또는 zip<br/>.esp · JCAMP-DX"] --> B["파일 읽기<br/>nmrio.py · nmr2d.py"]
    B -->|원시 FID| C["창 함수, 제로 필링, FFT,<br/>군지연 제거<br/>dsp.py"]
    B -->|처리된 데이터| D["위상과 기준선<br/>dsp.py"]
    C --> D
    D --> E["피크, 적분, 다중선<br/>analysis.py"]
    E --> F["선 피팅<br/>fitting.py"]
    G["SMILES<br/>smiles.py · shifts.py"] --> H["구조 확인<br/>verify.py"]
    E --> H
    E --> I["보고서 · CSV · SVG<br/>.nmrs 세션"]
    F --> I
```

처리는 항상 FID나 처음 읽은 데이터에서 다시 시작하므로 어떤 설정이든 손실 없이 바꾸거나 되돌릴 수 있습니다. 위상 보정은 복소 스펙트럼에 0차와 1차 위상을 곱하며, 파일에 허수부가 없으면 힐베르트 변환으로 만듭니다. 잡음 수준은 32개 구간 가운데 가장 조용한 구간의 표준편차이고, 피크 문턱값은 여기에 *Sensitivity*를 곱한 값입니다.

### 파일 구성

모든 모듈은 `nmranalyzer/` 패키지에 있습니다.

| 파일 | 내용 |
|---|---|
| `app.py` | tkinter 화면, 그래프, 조작 |
| `nmrio.py` | 형식별 읽기 코드와 `Spectrum` 모델 |
| `dsp.py` | FFT, 창 함수, 위상, 기준선, 잡음 추정 |
| `analysis.py` | 피크 찾기, 적분, 다중선, 조성 |
| `fitting.py` | pseudo-Voigt 분리(Levenberg-Marquardt) |
| `solvents.py` | 잔류 용매의 화학적 이동과 자동 보정 |
| `export.py` | SVG 그래프 내보내기, 세션 저장과 불러오기 |
| `prefs.py` | 최근 파일, 창 크기, 기억한 기본값 |
| `nmr2d.py` | Bruker 2D 읽기, 타일 풀기, 교차 피크 찾기 |
| `contour.py` | marching squares 등고선 |
| `plot2d.py` | 2D 등고선 창 |
| `smiles.py` | SMILES 해석, 분자식/분자량/DBE, 대칭 분류 |
| `depict.py` | 2D 구조 배치와 그리기 |
| `shifts.py` | ¹H와 ¹³C 화학적 이동의 가산성 추정 |
| `verify.py` | 신호와 예측 환경의 대조. 구조 창과 벤치마크가 함께 사용 |
| `structwin.py` | 구조 창과 적분값 대조 |
| `selfupdate.py` | 업데이트 확인, 내려받기, SHA-256 검증, 설치 |

그 밖에 `tests/`(테스트와 데이터 생성기), `run_tests.py`, `benchmark/`(정확도 측정과 그 데이터), `education/`(학습지와 시뮬레이션 스펙트럼), `packaging/`(설치 파일), `run.command` / `run.sh` / `run.bat` 실행 스크립트가 있습니다.

## 구현 노트

**축 규약.** 모든 읽기 코드는 Bruker 배치로 통일합니다. 인덱스 0이 왼쪽(높은 ppm) 끝이고 `ppm(i) = OFFSET - i * SW / (SF * SI)`입니다.

**FID 처리.** `dsp.transform`은 창 함수를 곱하고, 제로 필링을 하고, 첫 점에 `FCOR`를 곱하고, 변환한 다음, 빈 *k*에 `exp(2πi·k·GRPDLY/N)`을 곱해 Bruker 디지털 필터의 군지연을 없앱니다. 이것은 순환 이동이며, 정수 단위로 옮기는 방법과 달리 `GRPDLY`의 소수 부분까지 처리합니다. 출력 빈 *i*의 주파수는 `(N/2 − i)·SW/N`입니다.

개발 중에 TopSpin과 비교해 확인했습니다. 500 MHz 데이터의 원시 `fid`를 변환하고 TopSpin의 `PHC0`를 맞추면 65536개 점 전체에서 제공된 `1r`과 점 하나의 어긋남도 없이 일치합니다. 이 데이터는 저장소에 없습니다.

**기준선.** 프로그램에서 `spline`이라고 부르는 기본 방법은 여러 국소 기준점 사이를 직선으로 보간합니다. 기준점은 구간마다 가장 낮은 20 %의 중앙값이고, 다시 중앙값으로 평활합니다. 그래서 강한 용매선의 꼬리가 남긴 완만한 굴곡을 따라갈 수 있습니다. 전체를 하나의 다항식으로 맞추는 `poly`는 그렇게 하지 못하므로 완만하게 기운 기준선에만 쓰세요. 용매선이 분석 물질보다 약 1000배 큰 TFA-d 스펙트럼에서 이 방법은 방향족 영역의 S/N을 약 10에서 약 115로 높였습니다(직접 잰 스펙트럼이며 저장소에는 없습니다).

**피크 찾기.** 후보는 `sensitivity × noise`를 넘어야 하고, *동시에* 같은 크기만큼 돌출해야 합니다. 돌출도는 양옆 골짜기 가운데 높은 쪽에서 잰 높이입니다. 돌출도를 보지 않으면 넓은 선 위의 잔물결이 수십 개의 가짜 "피크"로 잡힙니다. 꼭짓점 위치는 포물선 보간으로 다듬습니다.

**다중선.** 선 간격이 같고 세기가 파스칼 삼각형을 따르면 s/d/t/q/quint/sext/sept입니다. 세기가 같은 네 선의 간격이 *J₂, J₁−J₂, J₂*이면 `dd`이고, 여섯 선이 2-2 형태이면 `dt`입니다. 나머지는 데이터가 뒷받침하지 않는 형태로 억지로 맞추지 않고 `m`으로 둡니다.

**피팅.** η를 공유하는 pseudo-Voigt 선 `η·Lorentzian + (1−η)·Gaussian`의 합에 직선 기준선을 더하고, 해석적 미분을 쓰는 Levenberg-Marquardt로 최적화합니다. 면적은 닫힌 식으로 계산하므로 적분 창 밖으로 나간 꼬리의 세기도 들어갑니다.

합성 데이터로 확인했습니다. 4 Hz 떨어지고 선폭이 3 Hz이며 면적비가 2:1인 로렌츠 선 두 개를 면적 0.25 %, 폭 0.001 Hz 이내로 복원합니다. 같은 구간을 단순히 더하면 5.5 % 작게 나오고 두 선을 나눌 수도 없습니다.

### JCAMP-DX

개발 중에 실제 파일 10개로 확인했습니다. 모든 ASDF 형식을 쓰는 Robert J. Lancashire의 적합성 시험 파일들과 ACD가 내보낸 1H 스펙트럼입니다. 열 개 모두 선언된 `##NPOINTS`와 정확히 같은 점 수로 해독되고, NMR 파일은 선언된 `FIRSTY`, `MAXY`, `MINY`를 재현합니다. 이 파일들은 저장소에 없습니다. 대신 TopSpin이 내보낸 실측 파일 하나가 있고 테스트가 그것을 읽습니다.

TopSpin은 스펙트럼을 `NTUPLES`로 씁니다. 이때 축의 단위는 `XUNITS`가 아니라 `UNITS` 목록에 있고, 주파수는 창의 끝에서부터 셉니다. 그래서 파일의 `OFFSET`으로 축을 맞춥니다.

합성 테스트로는 찾지 못했을 점이 네 가지 있습니다.

* SQZ와 DIF 파일에서는 가로축 값이 구분자 없이 첫 세로축 값으로 이어집니다(`5000.03B1399T...`). 그래서 공백으로 나눌 수 없고, 줄 전체를 ASDF로 해독한 뒤 맨 앞 값을 버립니다.
* 가로축 값에는 소수점이 있지만 세로축 문자 집합에는 없습니다.
* **`E`는 뜻이 둘입니다.** SQZ의 숫자 5이면서 지수 표시입니다. AFFN 지수를 인정하면 `1946E434`가 1946×10⁴³⁴ = 무한대로 읽힙니다. JCAMP 데이터 표는 지수 표기를 쓰지 않으므로 지수를 해석하지 않습니다.
* 실제 파일은 데이터 옆에 구조, 지정, 피크 블록이 함께 있는 다중 블록 `LINK` 문서인 경우가 많아 스펙트럼 블록을 골라야 합니다.

`blckpac1.jdx`는 맞지 않는 것처럼 보이지만 그렇지 않습니다. 헤더에 `MAXY= -.006136`, `MINY= .19`로 최댓값이 최솟값보다 작게 적혀 있습니다. 데이터의 첫 세로축 값이 실제로 −0.006136이므로 파일의 표기가 틀린 것입니다.

### Bruker 2D 부분행렬 배치

`pdata/N/2rr`은 행 순서로 저장되어 있지 **않습니다**. F2 방향 `XDIM`점(`procs`)과 F1 방향 `XDIM`점(`proc2s`) 크기의 타일로 나뉘고, 타일이 하나씩 차례로 기록됩니다. 타일 사이와 타일 안은 모두 행 우선 순서입니다. 파일을 보통 행렬처럼 읽으면 뒤섞인 스펙트럼이 됩니다.

화학적 이동을 아는 피크를 넣은 합성 데이터로 확인했습니다. 타일을 푼 행렬은 원본과 비트 단위로 같고 교차 피크는 0.008 ppm 이내에 놓입니다. 같은 파일을 행 우선으로 읽으면 피크 높이 전체만큼 차이가 나므로, 배치가 틀렸다면 이 테스트에서 드러났을 것입니다.

원시 `ser` 처리는 실측 COSY(QF)와 실측 HSQC(Echo-Antiecho)로 시험합니다. 핵종, 검출 방식, 두 축의 기준 위치와 폭이 TopSpin의 `procs`, `proc2s`와 일치합니다. 간접 축의 폭은 `SW`에서 읽습니다. `acqu2s`의 `SW_h`는 옛 값이 남아 있을 수 있기 때문입니다.

**SMILES와 수소 세기.** 암시적 수소는 표준 원자가에서 구합니다. 틀리기 쉬운 점이 하나 있습니다. 케쿨레 구조에서 형식적 이중결합을 가진 방향족 원자는 시그마 결합 수보다 결합을 하나 더 씁니다. 탄소는 항상 그렇지만 질소는 피리딘형일 때만 그렇습니다. 시그마 이웃이 이미 셋이면 비공유 전자쌍을 내놓고 있기 때문입니다. 조건 없이 하나를 더하면 N-치환 피롤형 질소마다 수소가 생겨 카페인이 C8H13N4O2가 되었습니다. 피리딘, N-메틸피롤, 퓨란, 싸이오펜, 인돌, 카페인을 포함한 구조 22개로 확인했습니다.

**구조 그리기.** 고리는 정다각형입니다. 접합 고리는 이미 놓인 고리와 공유하는 결합을 기준으로 뒤집어 놓고, 떨어진 고리계는 연결된 결합에서 멀어지는 방향으로 돌립니다. 이중결합이나 방향족 결합의 두 번째 선은 고리 *안쪽*에 그려야 합니다. 결합 벡터의 한쪽으로 고정해 그리면 접합 방향족이 찌그러진 다각형처럼 보입니다.

**PNG와 SVG.** PNG 내보내기는 없습니다. 그래프를 래스터로 만들려면 글자를 그려야 하는데, tkinter는 이미지에 글자를 쓸 수 있는 글꼴 엔진을 제공하지 않습니다. 직접 만든 PNG에는 글자가 모두 빠지게 됩니다. SVG는 글자를 실제 텍스트로 유지하고, 확대해도 흐려지지 않고, ASCII가 아닌 스펙트럼 제목도 처리하며, Word, PowerPoint, Illustrator에서 바로 불러올 수 있습니다.

### ACD `.esp` 형식

공개된 문서가 없어서 파일을 직접 분석해 알아냈습니다. 길이가 앞에 붙은 문자열 `(C) ACD 1994`와 `.ESP.( V 1.0 )` 다음에 간단한 태그/길이/값 헤더가 옵니다. 태그 1바이트, 길이 1바이트, 그 길이만큼의 바이트가 이어지고 0 태그로 끝납니다. 필요한 태그는 다음과 같습니다.

| 태그 | 뜻 |
|---|---|
| `0x03` | 스펙트럼 폭, Hz (float32) |
| `0x04` | 스펙트럼 중심, 기준에서의 Hz (float32) |
| `0x05` | 관측 주파수, MHz (float32) |
| `0x10` | 저장된 실수 점 개수의 **절반** (int32) |
| `0x0A` `0x11` `0x19` `0x0B` `0x0E` | 제목, 용매, 펄스 프로그램, 날짜, 온도 |

헤더 뒤에 float32 블록 두 개가 실수부, 허수부 순서로 옵니다. 각각 `2 × 태그 0x10`점이고 **낮은 ppm에서 높은 ppm** 순서로, Bruker와 반대입니다. 축은 `right = tag0x04/SF − SW/(2·SF)`이며 오름차순입니다.

교차 확인: 이 방식으로 읽으면 같은 장비에서 나온 서로 관련 없는 `.esp` 파일 세 개의 TFA-d 선이 11.4998, 11.5004, 11.5001 ppm에 놓입니다. 즉 ACD가 셋 모두를 용매 기준 정확히 11.50으로 맞춰 두었던 것입니다.

## 테스트와 검증

```bash
python3 run_tests.py
```

테스트 145개가 있으며 약 20초가 걸리고 창이 필요 없습니다. 형식의 함정(`E`/SQZ 중의성, DIF 검사점, Bruker 부분행렬 타일 풀기, `.esp` 축 뒤집힘), 수치 결과(직접 DFT와 비교한 FFT, 분리한 면적, 방향족 수소 수), 실측 1D·2D 스펙트럼, 업데이트 기능을 다룹니다. 대부분의 테스트는 States 검출 방식의 원시 `ser`와 일부러 까다롭게 채운 행까지 포함해 데이터를 스스로 만듭니다.

정확도는 벤치마크 두 개로 잽니다. 데이터와 결과가 저장소에 들어 있습니다.

```bash
python3 benchmark/spectra.py    # 피크 찾기, 적분, 피팅. 약 5초
python3 benchmark/run.py        # 구조 확인. 약 3초
```

| 부분 | 비교 대상 | 결과 |
|---|---|---|
| 피크 찾기 | 선 5개짜리 합성 스펙트럼, S/N 20 | 선의 97 %를 찾고 잘못 찾은 것은 없음. S/N 10에서는 49 %, S/N 5에서는 0 % |
| 적분 | 위와 같음, S/N 20과 100 | 평균 오차 7.6 %와 2.0 % |
| 피크 찾기 | 실측 에틸벤젠의 지방족 선 7개 | 7개 모두 찾고 작은 봉우리 3개를 더 찾음. 위치 오차 평균 0.0003 ppm 이내 |
| 적분 | 실측 에틸벤젠, 5 : 2 : 3 | 평균 오차 2.2 % |
| 2D 축 | 실측 COSY와 HSQC | TopSpin과 기준 위치 0.02 ppm 이내, 폭 0.1 Hz 이내 |
| 구조 확인, 판정 | nmrshiftdb2의 신호 지정 스펙트럼 581개 | 맞는 구조의 2.8 %, 틀린 구조의 0.4 %를 통과시킴 |
| 구조 확인, 순위 | 분자식이 같은 구조 쌍 1,156개 | 맞는 구조가 더 좋은 점수를 받는 AUC 0.663, 예측 양성자 수가 다른 406쌍에서는 0.845 |

실측 2D 스펙트럼의 교차 피크 위치는 독립된 피크 목록과 비교하지 않았습니다. 벤치마크의 방법, 데이터 출처, 라이선스는 [`benchmark/README.md`](benchmark/README.md)에 있습니다.

저장소에 없는 파일로 개발 중에 확인한 것이 두 가지 있습니다. 1D 변환과 TopSpin `1r`의 비교, 그리고 실제 파일 10개로 한 JCAMP-DX 읽기입니다. [구현 노트](#구현-노트)를 보세요.

## 한계

- 2D 처리는 TopSpin 2.1에서 잰 COSY 하나와 HSQC 하나로만 확인했습니다. 다른 장비의 데이터가 잘못 나오면 알려 주세요. 큰 도움이 됩니다.
- 약한 선은 놓칩니다. *Sensitivity* 기본값 8에서는 선의 높이가 잡음의 약 8배는 되어야 합니다. 더 약한 선을 찾으려면 값을 낮추세요.
- 구조 확인으로 구조를 확정할 수는 없습니다. 화학적 이동 추정이 거칠어서 맞는 구조도 대부분 떨어집니다.
- 선폭 넓힘과 제로 필링에는 원시 FID가 필요합니다. `.esp` 파일과 처리된 데이터에는 위상과 기준선 보정만 쓸 수 있습니다.
- 다중선은 칠중선까지와 `dd`, `dt`를 알아봅니다. 나머지는 모두 `m`입니다.
- *Auto Integrate*는 간격이 20 Hz 이하인 피크를 묶고, 가장 강한 40개 묶음만 남깁니다.
- 화학적 이동 추정은 가산성 규칙이라 천연물처럼 특이한 구조에서는 잘 맞지 않습니다. 회전 장벽은 무시합니다.
- 세션에는 스펙트럼이 아니라 경로가 저장됩니다. 파일이 옮겨진 스펙트럼은 빠지고 경고에 이름이 나옵니다.
- PNG 내보내기는 없습니다.

## 문제 해결

- **`No module named '_tkinter'`**: Tk 없이 빌드된 Python입니다. [소스에서 실행](#소스에서-실행)을 보세요.
- **Windows나 macOS가 실행을 막습니다**: [Windows](#windows)와 [macOS](#macos)를 보세요.
- **"no Bruker experiment (acqus) found"**: `acqus`가 들어 있는 실험 폴더나 그 폴더의 zip을 고르세요.
- **피크가 너무 많거나 적습니다**: 필요한 범위로 확대한 뒤 Peaks 탭의 *Sensitivity*를 바꾸세요. 기본값은 잡음의 8배입니다.
- **"Could not identify the solvent"**: 파일에 아는 용매 이름이 없습니다. 프로그램이 아는 용매는 CDCl₃, DMSO-d₆, D₂O, acetone-d₆, CD₃CN, CD₃OD, C₆D₆, THF-d₈, toluene-d₈, DMF-d₇, CD₂Cl₂, pyridine-d₅, TFA-d입니다. 다른 용매는 Reference 모드로 맞추세요.
- **세션을 열었는데 스펙트럼이 없습니다**: 원본 데이터가 옮겨졌습니다. 제자리에 두거나 다시 불러오세요.
- **전환율이 거꾸로 나옵니다**: [전환율과 몰비](#전환율과-몰비)를 보세요.

## 교육 자료

[`education/`](education/README.md)에 학생용 3시간 수업 자료가 있습니다(영어). [학습지](education/student-worksheet.md), [강사용 안내](education/instructor-notes.md), 시뮬레이션 스펙트럼 다섯 개와 [정답](education/datasets/ANSWERS.md)입니다. 스펙트럼은 `education/make_datasets.py`로 만들기 때문에 모든 답이 정확히 정해져 있습니다.

## 직접 빌드하기

`v*` 태그를 푸시할 때마다 GitHub Actions가 세 플랫폼을 모두 빌드해 릴리스에 붙입니다. Windows 실행 파일은 macOS나 Linux에서 교차 컴파일할 수 없으므로 각 플랫폼의 러너에서 따로 빌드합니다.

지금 쓰는 컴퓨터용으로 빌드하려면 다음과 같이 합니다.

```bash
pip install pyinstaller
pyinstaller --noconfirm --clean --distpath dist-app packaging/nmr-analyzer.spec
```

## 인용

보관된 릴리스를 인용해 주세요.

> Lim, J., Kim, K., Shin, J., Ji, H., Lee, S., & Lee, J. (2026). *NMR Analyzer: a
> noise-adaptive, dependency-free desktop application for reproducible 1D and 2D NMR
> analysis* (Version 1.6.1) [Computer software]. Zenodo.
> https://doi.org/10.5281/zenodo.24083380

대표 DOI [10.5281/zenodo.23682459](https://doi.org/10.5281/zenodo.23682459)는 항상 최신 릴리스로 연결됩니다. 전체 메타데이터는 `CITATION.cff`에 있습니다.

## 저자

Jongsu Lim, Kyungsik Kim, Jaeho Shin, Hyunsung Ji, Seung-Eon Lee, Jinho Lee

## 기여와 문제 신고

버그 신고, 열리지 않는 스펙트럼, 수정 제안을 [이슈](https://github.com/jongsu-king/nmr-analyzer/issues)로 받습니다. 무엇을 했고, 어떤 일이 일어났고, 무엇을 기대했는지 적어 주세요. 열리지 않는 파일은 그 파일이나 매개변수 파일(`acqus`, `procs`)을 첨부해 주세요. [CONTRIBUTING.md](CONTRIBUTING.md)와 [행동 강령](CODE_OF_CONDUCT.md)(영어)도 참고하세요.

## 라이선스

MIT 라이선스입니다. [LICENSE](LICENSE)를 보세요.
