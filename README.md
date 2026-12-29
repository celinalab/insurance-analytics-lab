# Insurance Analytics Lab

보험·재보험 계리와 프라이싱 분석을 매주 하나씩 직접 구현해보는 프로젝트 모음입니다.

통계학과 R·Python·SQL 역량을 보험 실무 문제에 적용해서, **데이터 분석 → 인사이트 → 의사결정 제안**까지 이어지는 과정을 기록합니다.

## 프로젝트 목록

| 주차 | 주제 | 핵심 키워드 | 언어 |
|---|---|---|---|
| [01](week01-chain-ladder/) | Chain Ladder로 IBNR 준비금 추정 | 손해율 삼각형, 개발계수, Mack 표준오차 | Python |
| [04](week04-r-chainladder/) | R ChainLadder로 W01~W03 재현 + 결과 비교 | 도전자 모형 검증, BootChainLadder, 1년 CDR(Merz-Wüthrich) | R |

앞으로의 계획은 [ROADMAP.md](ROADMAP.md)를 참고하세요.

## 실행 환경

```bash
pip install -r requirements.txt
```

각 주차 폴더의 README에 실행 방법, 결과 해석, 생각해볼 질문이 정리되어 있습니다.

## 작업 방식

- 매주 새 프로젝트를 브랜치 + Pull Request로 만들고, 실행·검증·수정한 뒤 머지합니다.
- 모든 결과는 공개 데이터 또는 논문의 기준값과 비교해 검증합니다.
