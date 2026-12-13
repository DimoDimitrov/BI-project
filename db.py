"""Database access for the biodata PostgreSQL database."""
import psycopg

CONNECTION = "host=localhost dbname=biodata user=postgres password=12345"


def query(sql, params=()):
    """Run a SELECT and return (column names, rows). Every row is a tuple in the order of the SELECT."""
    with psycopg.connect(CONNECTION) as connection:
        cursor = connection.execute(sql, params)
        columns = []
        for column in cursor.description:
            columns.append(column.name)
        rows = cursor.fetchall()
    return columns, rows
