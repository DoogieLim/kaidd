# KAIDD 플랫폼 전수 조사 (2026-12-11 ~ 12-12)

> 목적: KAIDD(https://www.kaidd.re.kr)가 제공하는 **모든 플랫폼 모델** 중
> 실제로 동작하는 것이 무엇인지 라이브로 확인한 기록. 다른 세션이 이
> 조사를 이어갈 수 있도록 방법·결과·접수번호·입력 형식·남은 과제를 모두 담았다.
>
> 설계 원칙: **"숫자는 코드가, 해석은 LLM이"**. 라이브 서비스(무료 공용)는
> 함부로 두드리지 않는다 — 제출 전 사람 승인, ≥5s 간격, ≤2 재시도, 연속 실패 시 중단.

조사 방법 요약:
- 헤드리스 Chromium(Playwright)으로 KAIDD의 JS 폼을 실제 렌더링 후, 각
  플랫폼의 `data.ajax`(제출) / `result.ajax`(결과조회) 흐름을 사용.
- 잘못된 입력은 백엔드가 **HTTP 400 + 구체적 사유**를 돌려줌 → 이것으로
  각 모델의 (거의 문서화 안 된) 입력 형식을 역설계.
- 유효 입력은 PDB **3PTB(트립신+벤즈아미딘)**로 구성: 수용체 PDB, 리간드
  PDB, 복합체 PDB, 박스 중심 `-1.759, 14.461, 16.916`, 트립신+BPTI 2-서열 FASTA.
- 설치 도구: Playwright/Chromium(기본 제공), **Open Babel 3.1.0**(PDB→PDBQT 변환용, 조사 중 설치).

---

## 1. 최종 결과 — 플랫폼별 종합

| 플랫폼 | 상태 | 비고 |
|---|---|---|
| **AD3** | 🟢 가동 | 5개 하위모델 중 4개 제출 확인 + 1개(molfinder) 백엔드 살아있음(폼 버그) |
| **Motif Dr** | 🟢 가동 | 6개 하위모델 전부 제출 확인 (1개는 결과까지) |
| **WPLite** | 🟢 가동 | admet 결과까지 반환 |
| **MiLearn™** | 🔴 다운 | 4개 모델 전부 제출 즉시 HTTP 500 |
| **ReBADD Pro** | 🔴 다운 | 3개 모델 전부(제출 즉시 500) |
| **OncoNect** | ⚪ 제출도구 없음 | 설명 페이지만("플랫폼 활용"→플랫폼 목록으로 되돌아감) |
| **CEEK** | ⚪ 제출도구 없음 | 상동 |
| **Synbi** | ⚪ 제출도구 없음 | 상동 |
| **CSK Studio** | ⚪ 제출도구 없음 | 상동 |
| **Smart Pv** | ⚪ 제출도구 없음 | 상동 |
| **AI Drug** | 🟡 미조사 | 외부 로그인 앱(aidrug.apps.cloud.kbds.re.kr), 개인 계정 필요 → 로컬 세션으로 이관 |

**핵심 판별 근거:** 살아있는 백엔드(AD3/MotifDr/WPLite)는 잘못된 입력에
**HTTP 400 + 구체적 검증 메시지**를 돌려준다. 죽은 백엔드(MiLearn/ReBADD)는
입력과 무관하게 **HTTP 500 서버 크래시**("서버 통신 오류입니다")를 돌려준다.

---

## 2. 동작 확인 모델 — 상세 + 접수번호

접수번호(reception number)는 ~6개월 유효. 사이트의 "결과조회"에
입력하면 결과 조회 가능. 제출 이메일은 개인정보 보호를 위해 중립
placeholder(`noreply@example.com`) 사용.

### AD3 (platform path: `/platform/ad3/`)
| 하위모델 | 탭 | workflow | 입력 형식 | 접수번호 |
|---|---|---|---|---|
| docking | A | — | 수용체+리간드 구조 | (이전 세션: 실제 64초 실행 확인) |
| **complex** | C | `alphafold2` | **FASTA (서열 2개 이상)** — 단백질 복합체 예측 | `2026-PAMC-P5CEO` |
| **ak-scores2** | D | `ak_scores2` | 수용체 PDB + 리간드 PDB/MOL2/SDF | `2026-PAMD-N9097` |
| **dock-millions** | B | `dock_millions` | 수용체 PDB + box_center | `2026-PAMB-8SX95` |
| molfinder | E | — | (3절 참고 — 폼 버그로 제출 불가) | — |

### Motif Dr (platform path: `/platform/motifDr/`)
| 하위모델 | 탭 | 입력 형식 | 접수번호 |
|---|---|---|---|
| **mgk-site** | A | 수용체 PDB | (이전 세션: 결과까지 완료, 실모티브 좌표 반환) |
| **bg** | C | 수용체 PDB + 리간드 PDB/MOL2/SDF + email | `2026-PCMC-4TV9S` |
| **gddl** | B | 수용체 PDB + 리간드 + box_x/y/z + box_length + random_seed | `2026-PCMB-638ID` |
| **mgk-pep** | E | 수용체 PDB + box_x/y/z + email | `2026-PCME-G21WB` |
| **mlg** | D | complex_pdb + receptor_pdb + receptor **PDBQT** + mode(de_novo) + num_mols + reference_ligand_name(=리간드 잔기명, 예 `BEN`) + box + size | `2026-PCMD-ZYI24` |
| **msk** | F | 수용체 PDB + database(10k/50k) + 잔기 3개↑, 형식 `Chain.Resnum`(정규식 `^\w\.\d{1,4}\w?$`, 예 `A.57`) | `2026-PCMF-Z22Z6` |

### WPLite (platform path: `/platform/wpLite/`)
| 하위모델 | 입력 | 결과 |
|---|---|---|
| **admet** | SMILES(텍스트) | **완료·실결과**: MW, logP, TPSA, 용해도, 투과도, BBB, PPB%, hERG, Ames, DILI 등 (아스피린 제출 시 MW 180.159, BBB 0.811, 경구생체이용률 0.873 등) |

> WPLite/admet은 이 저장소 파이프라인에 `wplite` 모델로 통합되어 있음
> (`src/kaidd/schema.py`, `src/kaidd/admet.py`). 단 라이브 submit은 폼 필드
> 미확인이라 가드 처리(`LiveTransport`가 거부), Mock 경로는 완전 구현.

---

## 3. AD3/molfinder — 미해결(백엔드는 살아있음)

molfinder는 **KAIDD 쪽 폼/백엔드 불일치 버그**로 공개 폼에서 제출 불가.
입력 형식 문제가 아니므로 **형식을 더 바꿔가며 시도하지 말 것.**

- `fn_data()`가 `smiles` 필드를 **텍스트 입력(#paramKey13)**에서 보냄.
- 그러나 백엔드는 `smiles`를 **파일로 검증** → 텍스트 값에 대해
  `{"smiles":["Invalid file type."]}` 반환.
- 업로드 파일(model_data)을 `.tsv/.smi/.csv/.sdf/.txt/.mol2` 6종으로
  바꿔도 **동일하게 실패**(파일은 `model_data`에 매핑, `smiles`용 파일
  입력은 폼에 아예 없음).
- 결론: 현재 공개 폼 구조로는 유효 제출 불가 = **KAIDD UI 버그**.
  백엔드 자체는 살아있음(형제 AD3 모델들처럼 구조화된 400 반환).
- FormData 조작(파일 입력 이름을 강제로 `smiles`로 변경)은 **의도적으로
  시도하지 않음** — 서비스가 제공하지 않는 경로를 꾸며내고 잘못된
  GPU 작업을 큐에 넣을 수 있어서.

---

## 4. 다운/도구없음 상세

- **MiLearn™** (aicad·aigpro·aikpro·aip450, paramKey1 A/B/C/D): 4종 모두
  제출 즉시 HTTP 500 + "서버 통신 오류입니다. 관리자에게 문의해주세요."
  (plain POST, 완전 폼, 브라우저 UI 세 경로 모두 동일). → **백엔드 다운.**
- **ReBADD Pro** (DGen·GraphAffNet·Pseq2Sites): DGen과 Pseq2Sites 모두 500.
  Pseq2Sites는 **유효한 유비퀴틴 서열**(파일/박스 불필요)로 테스트했는데도
  500이라, 입력 문제가 아닌 **백엔드 다운** 확정. GraphAffNet도 같은 백엔드.
- **OncoNect / CEEK / Synbi / CSK Studio / Smart Pv**: 랜딩(설명) 페이지만
  존재. "플랫폼 활용" 버튼은 `fn_menu_move('/home/kor/.../platform/index.do')`로
  **플랫폼 목록으로 되돌아갈 뿐** 실제 제출 폼(fn_data/파일입력/탭)이 없음.

---

## 5. 남은 과제 — AI Drug (로컬 세션으로 이관)

AI Drug(https://aidrug.apps.cloud.kbds.re.kr/)는 KAIDD 본체와 별개인
**외부 로그인 앱**. 클라우드 세션에서는 사용자가 로그인할 브라우저를
띄울 수 없어(헤드리스) 미조사. **데스크톱 앱의 로컬 Claude Code 세션 +
내장 브라우저**로 진행해야 함(사용자가 직접 로그인 → 세션이 렌더된
페이지를 읽어 분석).

### 로컬 세션 인수인계 프롬프트
```text
# 작업: KAIDD "AI Drug" 플랫폼 조사 (로컬 세션, 내장 브라우저)

## 먼저 할 일
이 저장소(kaidd)의 메모리 노트와 docs/kaidd-platform-investigation.md 를
먼저 읽어줘. 지금까지의 KAIDD 플랫폼 조사 결과가 전부 정리돼 있음.

## 배경
KAIDD 11개 플랫폼 중 동작하는 것을 라이브로 조사 완료(위 문서 참고).
유일하게 남은 것이 AI Drug — 외부 로그인 앱이라 클라우드 세션에선
확인 불가여서 이 로컬 세션으로 넘어왔음.
AI Drug URL: https://aidrug.apps.cloud.kbds.re.kr/ (로그인 필요)

## 과제
내장 브라우저(browser pane)를 띄워줘. 내가 직접 AI Drug에 로그인할 거야.
로그인 후 화면들을 읽기 전용으로 둘러보고 분석해줘:
1. 제공 기능/모델 목록
2. 각 모델의 입력 요구사항(파일·필드·형식)
3. 결과 조회/출력 방식
4. KAIDD 본체 플랫폼(AD3·MotifDr·WPLite)과 무엇이 다른지/겹치는지
5. 실제로 쓸 만한지(동작 여부)

## 보안·운영 규칙 (중요)
- 아이디/비밀번호는 네가 묻지 말고, 내가 브라우저에 직접 입력한다.
  채팅으로 자격증명 받지 마.
- 내 실제 개인 계정이다. 읽기(둘러보기)는 OK지만, 실제 작업 제출·결제·
  데이터 생성/변경/삭제는 반드시 먼저 나한테 확인받고 해.
- 네가 보는 것/하려는 것을 그때그때 알려줘.

## 마무리
조사 결과는 메모리 노트 + docs/kaidd-platform-investigation.md 에 추가해줘.
설계 원칙: "숫자는 코드가, 해석은 LLM이", 라이브 서비스는 함부로 두드리지 않기.
```

---

## 6. 재현 방법 (다른 세션용)

1. 테스트 구조 준비: PDB 3PTB를 받아 수용체/리간드/복합체/박스로 분리
   (`files.rcsb.org/download/3PTB.pdb`; `REQUESTS_CA_BUNDLE=/root/.ccr/ca-bundle.crt`).
2. 단백질-단백질 복합체(AF2)용: 2-서열 FASTA(예: 트립신 + BPTI).
3. PDBQT 필요 모델(mlg): `obabel receptor.pdb -O receptor.pdbqt -xr`.
4. 제출: Playwright로 플랫폼 `index.do` 로드 → `fn_view_page('<탭>', …)`로
   하위모델 폼 전환 → 파일/필드 채우고 `fn_data` 호출 → `data.ajax` 응답에서
   `receptionNumber` 확인 → `result.ajax`(`paramKey50`=접수번호)로 상태 조회.
5. 프록시: `chromium.launch({proxy:{server: process.env.HTTPS_PROXY}, …})`,
   `ignoreHTTPSErrors:true`, `args:['--no-sandbox','--disable-dev-shm-usage']`.

> 주의: 모든 라이브 제출은 사람 승인 후, 유효 입력으로만, 간격을 두고 1건씩.
> 잘못된 입력으로 무작정 쏘면 무료 GPU 큐에 실패 작업만 쌓인다(AD3/docking
> 교훈: 크램빈을 수용체+리간드로 넣어 입력 실패).

---

_메모리 노트 `kaidd-backend-liveness-2026-12` 에도 같은 결과가 요약돼 있어
같은 저장소의 다른 Claude Code 세션이 자동으로 참조한다. 이 문서는 사람과
비-Claude 맥락을 위한 커밋된 사본이다._
