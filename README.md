# CRISPRy-Cream

Web application for paired-end amplicon NGS analysis of AsCas12f1 editing outcomes.

## Run locally

```bash
pip install -r requirements.txt
uvicorn app:app --host 0.0.0.0 --port 8000
```

Open `http://localhost:8000`.

## Docker

```bash
docker build -t crispry-cream .
docker run --rm -p 8000:8000 crispry-cream
```

See the application interface and API documentation at `/docs` after starting the server.

## Notes

This repository contains a FastAPI application and the supplied NGS pipeline. Validate results with suitable controls and representative experimental FASTQ data before research use. This application is not a substitute for independent scientific review.
